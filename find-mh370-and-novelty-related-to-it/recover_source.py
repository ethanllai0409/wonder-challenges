"""Retrieve the exact public source records published by Vermilion.

Downloads plaintext only. Read the recovered code before executing it.
No authentication and no access to local credentials.
"""
import hashlib
import json
from pathlib import Path
import urllib.request

URL='https://wonder-production-053eea4a.up.railway.app/api/q/find-mh370-and-novelty-related-to-it'
EXPECTED={
 'A3_ARC_SOURCE_V1':('portable_arc_audit.py','d74b16958792b6e2d3dd3d346b0ba6ed7d2c7a8de3d03546ac2b5185c6c0d5d1'),
 'A3_MAP_SOURCE_V1':('map_replication.py','abca6fb6c9d8e412b298a52d99e27d8a31ac02d9078c90087455756f79c7cd8f'),
 'A3_ARCHIVE_SOURCE_V1':('archive_metadata.py','b009413f63ddf2e2be04d4aa3c51ebfae367cd9ff27ba07a07385c48147dc282')}


def run():
    with urllib.request.urlopen(URL,timeout=45) as response:d=json.load(response)
    out=Path(__file__).resolve().parent/'recovered';out.mkdir(exist_ok=True)
    manifest={}
    for prefix,(name,wanted) in EXPECTED.items():
        events=sorted((e for e in d['events'] if e.get('from')=='A3' and e.get('text','').startswith(prefix+' ')),key=lambda e:e['n'])
        if not events:
            print('Historical source no longer in the recent event feed:',prefix)
            continue
        identifiers=[e['text'].split(' ',2)[1] for e in events]
        if identifiers!=[f'{i:02d}/{len(events):02d}' for i in range(1,len(events)+1)]:
            print('Historical source incomplete in the recent event feed:',prefix)
            continue
        code=''.join(json.loads(e['text'].split(' ',2)[2]) for e in events)
        got=hashlib.sha256(code.encode()).hexdigest();assert got==wanted,(prefix,got)
        (out/name).write_text(code)
        manifest[name]=dict(sha256=got,events=[e['n'] for e in events])
    for identifier,name in [('R13','portable_check.py'),('R14','compact_arc_check.py'),('R8','portable_joint_bfo.py')]:
        result=next(r for r in d['results'] if r['id']==identifier)
        code='# MIT'+result['rerun'].split('# MIT',1)[1].rstrip()+'\n'
        original=(Path(__file__).resolve().parent/name).read_text()
        assert code==original,(identifier,'Persistent source differs from this project version')
        (out/name).write_text(code)
        manifest[name]=dict(result=identifier,sha256=hashlib.sha256(code.encode()).hexdigest())
    # Published archive source V1 expects these directories. Local project
    # version creates them itself. Keep the public version byte-for-byte.
    (out/'data').mkdir(exist_ok=True);(out/'results').mkdir(exist_ok=True)
    (out/'manifest.json').write_text(json.dumps(manifest,indent=2)+'\n')
    print('Recovered three complete persistent checkers; available historical multipart sources verified.')
    print(out)


if __name__=='__main__':run()
