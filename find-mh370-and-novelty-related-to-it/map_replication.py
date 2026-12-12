"""Independent R1 replication, using explicit hole intersections.

Does not import or execute Cobalt's implementation. Public inputs pinned to
Lilani's published map revision. Units: equal-area projected metres.
"""
import csv
import hashlib
import json
from pathlib import Path
import urllib.request

from pyproj import Transformer
from shapely.geometry import shape, Polygon
from shapely.ops import transform, unary_union
from shapely import make_valid

ROOT=Path(__file__).resolve().parent
DATA=ROOT/'data'
OUT=ROOT/'results'
REV='48f36b2c5c2eddaaa01373f3d654ecf1ca9f6874'
BASE=f'https://raw.githubusercontent.com/lilani-dk/mh370-open-search-map/{REV}/layers/'
PROJECT=Transformer.from_crs('EPSG:4326','+proj=laea +lat_0=-36 +lon_0=91 +datum=WGS84 +units=m',always_xy=True).transform


def fetch(name):
    DATA.mkdir(exist_ok=True)
    filename=DATA/(name+'.geojson')
    if not filename.exists():
        print('Fetching',name,flush=True)
        with urllib.request.urlopen(BASE+name+'.geojson',timeout=60) as r:
            contents=r.read(30_000_001)
        if len(contents)>30_000_000:
            raise ValueError('Unexpectedly large input')
        filename.write_bytes(contents)
    return json.loads(filename.read_text(encoding='utf-8'))


def project_feature(feature):
    return make_valid(transform(PROJECT,shape(feature['geometry'])),method='structure',keep_collapsed=False)


def components(geometry):
    if geometry.geom_type=='Polygon':
        return [geometry]
    return [p for p in geometry.geoms if p.geom_type=='Polygon']


def run():
    OUT.mkdir(exist_ok=True)
    cov=unary_union([project_feature(f) for f in fetch('atsb-2014-2017-all-coverage')['features']])
    holes=unary_union([Polygon(r) for p in components(cov) for r in p.interiors])
    # Holes can contain covered islands: explicitly subtract the coverage union.
    missing_holes=holes.difference(cov)
    exterior_shells=unary_union([Polygon(p.exterior) for p in components(cov)])
    # Keep original one-based polygon IDs. make_valid on the complete
    # MultiPolygon can reorder members even when the footprint is unchanged.
    raw_gaps=shape(fetch('atsb-2014-2017-gaps')['features'][0]['geometry'])
    gs=[make_valid(transform(PROJECT,g),method='structure',keep_collapsed=False)
        for g in raw_gaps.geoms]
    oi=unary_union([project_feature(f) for f in fetch('oi-2018-coverage-traced')['features']])
    rows=[]
    for i,g in enumerate(gs,1):
        mapped=g.intersection(cov).area/1e6
        enclosed=g.intersection(missing_holes).area/1e6
        total=g.area/1e6
        # Independent decomposition of same map: subtract exterior of shells.
        other=g.difference(exterior_shells).area/1e6
        assert abs(total-mapped-enclosed-other)<1e-6
        rows.append(dict(id=i,total_km2=total,mapped_km2=mapped,enclosed_km2=enclosed,
                         exterior_km2=other,oi2018_tracing_km2=g.intersection(oi).area/1e6))
    summary={key:sum(r[key] for r in rows) for key in list(rows[0])[1:]}
    summary['majority_enclosed_ids']=[r['id'] for r in rows if r['enclosed_km2']>r['total_km2']/2]
    summary['all_enclosed_missing_holes_km2']=missing_holes.area/1e6
    summary['sha256']={p.name:hashlib.sha256(p.read_bytes()).hexdigest() for p in sorted(DATA.glob('*.geojson'))}
    (OUT/'independent_r1.json').write_text(json.dumps(summary,indent=2)+'\n')
    with (OUT/'independent_r1.csv').open('w',newline='') as f:
        writer=csv.DictWriter(f,fieldnames=list(rows[0])); writer.writeheader(); writer.writerows(rows)
    assert len(rows)==40
    assert summary['majority_enclosed_ids']==[14,33,40]
    print(json.dumps(summary,indent=2))


if __name__=='__main__':
    run()
