"""Independent R147/R148 replication with ZIP/XML (no openpyxl).
Reads public SITA workbook only. MIT Rose 2026.
"""
import json,hashlib,sys
from pathlib import Path
from zipfile import ZipFile
from xml.etree import ElementTree as ET
from datetime import datetime,timedelta
import numpy as np

NS={'m':'http://schemas.openxmlformats.org/spreadsheetml/2006/main'}


def col(s):
    n=0
    for c in s:
        if not c.isalpha():break
        n=26*n+ord(c)-64
    return n-1


def read(path):
    with ZipFile(path) as z:
        strings=[''.join(s.itertext()) for s in ET.fromstring(z.read('xl/sharedStrings.xml'))]
        # Discover SU Log through workbook relations rather than sheet ordering.
        wb=ET.fromstring(z.read('xl/workbook.xml'))
        sh=next(s for s in wb.find('m:sheets',NS) if s.get('name')=='SU Log')
        rid=sh.get('{http://schemas.openxmlformats.org/officeDocument/2006/relationships}id')
        rel=ET.fromstring(z.read('xl/_rels/workbook.xml.rels'))
        target=next(r.get('Target') for r in rel if r.get('Id')==rid)
        root=ET.fromstring(z.read('xl/'+target))
        out=[]
        for row in root.find('m:sheetData',NS):
            vals={}
            for c in row:
                v=c.find('m:v',NS)
                if v is None:continue
                value=v.text
                if c.get('t')=='s':value=strings[int(value)]
                else:
                    try:value=float(value)
                    except (ValueError,TypeError):pass
                vals[col(c.get('r'))]=value
            if vals.get(8)=='C-Channel RX':
                # Excel serial dates lose sub-microsecond precision as floats.
                # Source times are milliseconds; integer ms avoids cutoff artifacts.
                out.append({'time':int(round(vals[0]*86400000)),'channel':vals[3][4:8],
                            'type':vals.get(13),'power':vals[23],'cno':vals[24],'bfo':vals[25]})
    return out


def corr(a,b):return float(np.corrcoef(a,b)[0,1])


def replicate(path):
    rows=read(path)
    groups={k:sorted([r for r in rows if r['channel']==k],key=lambda z:z['time']) for k in ['3730','373E','3737']}
    a,b=groups['3730'],groups['3737']
    assert len(a)==len(b)==29
    ta=np.array([(r['time']-a[0]['time'])/1000 for r in a]);tb=np.array([(r['time']-b[0]['time'])/1000 for r in b])
    fade={}
    for k in ['power','cno','bfo']:
        u,v=[np.array([r[k] for r in g]) for g in [a,b]]
        fade[k]=dict(correlation=corr(u,v),rms=float(np.sqrt(np.mean((u-v)**2))),
                     changes=[float(q[-6:].mean()-q[:17].mean()) for q in [u,v]])
    pair_results=[]
    for cutoff in [.081,.05,.01]:
        # Build nearest matches in both directions, require mutual one-to-one
        # and cutoff; distinct from the original all-Cartesian-pairs method.
        c=groups['373E'];pairs=[]
        for i,r in enumerate(a):
            j=min(range(len(c)),key=lambda j:abs(c[j]['time']-r['time']))
            ii=min(range(len(a)),key=lambda k:abs(a[k]['time']-c[j]['time']))
            if ii==i and abs(r['time']-c[j]['time'])<=round(cutoff*1000):pairs.append((r,c[j]))
        p=dict(cutoff=cutoff,count=len(pairs),max_lag=max(abs(r['time']-s['time']) for r,s in pairs)/1000)
        for k in ['power','cno','bfo']:
            u=np.array([r[k] for r,s in pairs]);v=np.array([s[k] for r,s in pairs])
            p[k]=dict(max_difference=float(max(abs(u-v))),mean_difference=float(np.mean(u-v)),
                      correlation=corr(u,v),difference_correlation=corr(np.diff(u),np.diff(v)))
        pair_results.append(p)
    result=dict(source_sha256=hashlib.sha256(Path(path).read_bytes()).hexdigest(),
                total_call_rows=len(rows),channel_counts={k:len(v) for k,v in groups.items()},
                maximum_aligned_timing_difference=float(max(abs(ta-tb))),
                fades=fade,pairs=pair_results,
                free_space_loss_bound_db=float(20*np.log10(1+400*62/35000000)))
    out=Path(__file__).resolve().parent/'results';out.mkdir(exist_ok=True)
    (out/'call_replication.json').write_text(json.dumps(result,indent=2)+'\n')
    print(json.dumps(result,indent=2))
    return result


if __name__=='__main__':replicate(sys.argv[1])
