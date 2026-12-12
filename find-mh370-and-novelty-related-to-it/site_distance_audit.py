"""Geodesic arc-distance audit for R4 record-check coordinates.

Independent of R4 raster processing; it validates geographic context only.
"""
import csv
import json
import math
from scipy.optimize import minimize_scalar
from shapely.geometry import Point,LineString,shape
from shapely.ops import transform
from arc_sensitivity import arc_lon, SLANT, C, GEOD, SAT, ecef, norm, minus
from map_replication import ROOT, PROJECT, fetch

SITES=[('R4_hole6',-33.87390,94.45410),('R4_hole7',-37.94154,87.82790)]


def closest(lat,lon,h,slant=SLANT):
    """Minimize true WGS84 geodesic distance to a range-constrained arc."""
    def distance(p):
        longitude=arc_lon(p,h,slant)
        return GEOD.inv(lon,lat,longitude,p)[2]
    result=minimize_scalar(distance,bounds=(-41,-24),method='bounded',
                           options={'xatol':1e-11})
    p=result.x
    # Check the global minimum against a coarse scan, then local perturbations.
    assert result.success
    assert result.fun <= min(distance(-40+i*.1) for i in range(151))+.001
    assert result.fun <= distance(p+1e-5)+.001
    assert result.fun <= distance(p-1e-5)+.001
    sign=1 if norm(minus(SAT,ecef(lat,lon,h)))>slant else -1
    return result.fun*sign, p, arc_lon(p,h,slant)


def run():
    rows=[]
    reference=transform(PROJECT,shape(fetch('arc7')['features'][0]['geometry']))
    for name,lat,lon in SITES:
        for h in (0,3.048,6.096,9.144,12.192):
            for timing_us in (-60,-50,-30,0,30,50,60):
                signed,p,l=closest(lat,lon,h,SLANT+C*timing_us*1e-6/2)
                # Compare dense piecewise projected line to true geodesic result.
                coords=[(arc_lon(p-.1+i*.001,h,SLANT+C*timing_us*1e-6/2),p-.1+i*.001)
                        for i in range(201)]
                piece=transform(PROJECT,LineString(coords))
                projected_distance=transform(PROJECT,Point(lon,lat)).distance(piece)
                rows.append(dict(site=name,lat=lat,lon=lon,altitude_ft=h*1000/.3048,
                    timing_offset_us=timing_us,signed_arc_distance_nm=signed/1852,
                    closest_arc_lat=p,closest_arc_lon=l,
                    projected_vs_geodesic_difference_m=projected_distance-abs(signed)))
        d=transform(PROJECT,Point(lon,lat)).distance(reference)/1852
        print(name,'published 40k reference distance nm',d)
    out=ROOT/'results'
    with (out/'site_distance_scenarios.csv').open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
    summary=[]
    for site,lat,lon in SITES:
        group=[r for r in rows if r['site']==site and abs(r['timing_offset_us'])<=50]
        summary.append(dict(site=site,lat=lat,lon=lon,
            min_abs_distance_nm=min(abs(r['signed_arc_distance_nm']) for r in group),
            max_abs_distance_nm=max(abs(r['signed_arc_distance_nm']) for r in group),
            min_signed_distance_nm=min(r['signed_arc_distance_nm'] for r in group),
            max_signed_distance_nm=max(r['signed_arc_distance_nm'] for r in group),
            nominal_40k_distance_nm=next(r['signed_arc_distance_nm'] for r in group if r['altitude_ft']==40000 and r['timing_offset_us']==0),
            within20nm_all_scenarios=all(abs(r['signed_arc_distance_nm'])<20 for r in group)))
    result=dict(sites=summary,
        scenarios='0,10k,20k,30k,40k ft crossed with timing -50,-30,0,+30,+50 us; stress controls additionally +/-60 us',
        sign='positive is farther from satellite than the scenario arc',
        max_projected_vs_geodesic_distance_difference_m=max(abs(r['projected_vs_geodesic_difference_m']) for r in rows),
        limits='The 20 NM cutoff and timing offsets are screening scenarios, not confidence limits, flight bounds, evidence of missing search, or impact probabilities.')
    (out/'site_distance_summary.json').write_text(json.dumps(result,indent=2)+'\n')
    print(json.dumps(result,indent=2))


if __name__=='__main__':run()
