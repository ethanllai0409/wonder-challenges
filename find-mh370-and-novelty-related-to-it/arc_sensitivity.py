"""WGS84 end-of-flight geometry and reference-arc sensitivity.

Inmarsat Ashton et al. (2014) Tables 2--4, manually transcribed physical data.
No fitting of oscillator/ground-station frequency terms or flight trajectory.
"""
import csv
import json
import math
from pathlib import Path
import unittest

from pyproj import Transformer, Geod
from shapely.geometry import LineString, shape
from shapely.ops import transform

from map_replication import fetch, PROJECT, ROOT
from doppler_audit import K, dot

DEG=math.pi/180
C=299792.458  # km/s
A=6378.137
E2=6.6943799901413165e-3
GES=(-2368.8,4881.1,-3342.0)  # Table 2, km, rounded by original source
BIAS=-.495679  # Table 3 mean, seconds
BTO=.0184  # corrected 00:19:29 request, seconds
GEOD=Geod(ellps='WGS84')


def ecef(lat,lon,h=0):
    """Geodetic lat/lon degrees, altitude km -> ECEF km."""
    p,l=lat*DEG,lon*DEG
    n=A/math.sqrt(1-E2*math.sin(p)**2)
    return ((n+h)*math.cos(p)*math.cos(l),
            (n+h)*math.cos(p)*math.sin(l),
            (n*(1-E2)+h)*math.sin(p))


def unit(v):
    norm=math.sqrt(dot(v,v))
    return tuple(x/norm for x in v)


def minus(a,b):
    return tuple(x-y for x,y in zip(a,b))


def norm(v):
    return math.sqrt(dot(v,v))


def state(seconds_after_0010):
    """Cubic Hermite interpolation of adjacent Table 4 states; km and km/s."""
    p0=(18177.5,38051.7,440.0);v0=(.00160,-.00151,-.08188)
    p1=(18178.4,38050.8,390.5);v1=(.00150,-.00158,-.08321)
    t=seconds_after_0010/600
    return tuple((2*t**3-3*t*t+1)*a+(t**3-2*t*t+t)*600*b+
                 (-2*t**3+3*t*t)*c+(t**3-t*t)*600*d
                 for a,b,c,d in zip(p0,v0,p1,v1))


SAT=state(569.416)
NOM=(42164.7*math.cos(64.5*DEG),42164.7*math.sin(64.5*DEG),0)
SLANT=C*(BTO-BIAS)/2-norm(minus(SAT,GES))


def arc_lon(lat,h,slant=SLANT):
    """East branch of the range locus, at fixed geodetic latitude."""
    lo,hi=64.5,120.0
    f=lambda lon:norm(minus(SAT,ecef(lat,lon,h)))-slant
    if f(lo)*f(hi)>0:
        raise ValueError('Latitude does not intersect this branch')
    for _ in range(60):
        mid=(lo+hi)/2
        if f(mid)>0:hi=mid
        else:lo=mid
    return (lo+hi)/2


def basis(lat,lon):
    p,l=lat*DEG,lon*DEG
    return ((-math.sin(l),math.cos(l),0),
            (-math.sin(p)*math.cos(l),-math.sin(p)*math.sin(l),math.cos(p)),
            (math.cos(p)*math.cos(l),math.cos(p)*math.sin(l),math.sin(p)))


def direction(lat,lon,h,nominal=False):
    return unit(minus(NOM if nominal else SAT,ecef(lat,lon,0 if nominal else h)))


def compensation_residual(lat,lon,h,groundspeed,track,down=0):
    """Aircraft velocity contribution only, Hz; speeds in m/s."""
    east,north,up=basis(lat,lon)
    t=track*DEG
    vh=tuple(groundspeed*(math.sin(t)*e+math.cos(t)*n) for e,n in zip(east,north))
    v=tuple(x-down*z for x,z in zip(vh,up))
    return K*(dot(v,direction(lat,lon,h))-dot(vh,direction(lat,lon,h,True)))


class Tests(unittest.TestCase):
    def test_ecef_independent_library(self):
        trans=Transformer.from_crs('EPSG:4979','EPSG:4978',always_xy=True)
        for lat in (-40,-33,0,55):
            for h in (0,6.096,12.192):
                check=trans.transform(94,lat,h*1000)
                for x,y in zip(ecef(lat,94,h),check):
                    self.assertAlmostEqual(x*1000,y,places=6)

    def test_hermite_endpoints(self):
        self.assertEqual(state(0),(18177.5,38051.7,440.0))
        self.assertEqual(state(600),(18178.4,38050.8,390.5))

    def test_range_solutions(self):
        for lat in (-40,-35,-30,-25):
            for h in (0,6.096,12.192):
                self.assertAlmostEqual(norm(minus(SAT,ecef(lat,arc_lon(lat,h),h))),SLANT,places=8)

    def test_vertical_increment_exactly_heading_independent(self):
        for lat in (-40,-35,-30,-25):
            lon=arc_lon(lat,6.096)
            inc=[compensation_residual(lat,lon,6.096,250,a,80)-
                 compensation_residual(lat,lon,6.096,250,a,0) for a in range(360)]
            self.assertLess(max(inc)-min(inc),1e-9)


def run():
    out=ROOT/'results';out.mkdir(exist_ok=True)
    # Same-latitude separations exceed perpendicular offsets. Use projected
    # closest-point distances between dense curves for practical gap screening.
    lats=[-40+i*.02 for i in range(751)]
    curves={}
    for height in (0,6.096,12.192):
        for dt in (-50,0,50):
            key=f'h{height:g}_dt{dt}'
            coords=[(arc_lon(lat,height,SLANT+C*dt*1e-6/2),lat) for lat in lats]
            curves[key]=transform(PROJECT,LineString(coords))
    ref=transform(PROJECT,shape(fetch('arc7')['features'][0]['geometry']))
    gaps=shape(fetch('atsb-2014-2017-gaps')['features'][0]['geometry'])
    rows=[]
    for i,g in enumerate(gaps.geoms,1):
        pg=transform(PROJECT,g)
        row=dict(id=i,centroid_lon=g.centroid.x,centroid_lat=g.centroid.y,
                 published_reference_min_nm=pg.distance(ref)/1852)
        for key,curve in curves.items():row[key+'_min_nm']=pg.distance(curve)/1852
        row['inside_20nm_all_scenarios']=all(row[k+'_min_nm']<=20 for k in curves)
        row['inside_20nm_some_scenarios']=any(row[k+'_min_nm']<=20 for k in curves)
        rows.append(row)
    with (out/'arc_gap_sensitivity.csv').open('w',newline='') as f:
        writer=csv.DictWriter(f,fieldnames=list(rows[0]));writer.writeheader();writer.writerows(rows)
    bearing_rows=[]
    for lat in (-40,-37.5,-35,-32.5,-30,-27.5,-25):
        for height in (0,6.096,12.192):
            lon=arc_lon(lat,height)
            horiz=[compensation_residual(lat,lon,height,500*1852/3600,a) for a in range(360)]
            inc=[compensation_residual(lat,lon,height,500*1852/3600,a,80)-horiz[a] for a in range(360)]
            up=basis(lat,lon)[2]
            elev=math.asin(dot(up,direction(lat,lon,height)))/DEG
            bearing_rows.append(dict(lat=lat,lon=lon,altitude_km=height,
                elevation_deg=elev,horizontal_residual_min_hz=min(horiz),
                horizontal_residual_max_hz=max(horiz),
                horizontal_peak_to_peak_hz=max(horiz)-min(horiz),
                descent80_increment_hz=inc[0],
                descent_increment_heading_spread_hz=max(inc)-min(inc)))
    with (out/'compensation_sensitivity.csv').open('w',newline='') as f:
        writer=csv.DictWriter(f,fieldnames=list(bearing_rows[0]));writer.writeheader();writer.writerows(bearing_rows)
    # Quantify displacement near each sampled latitude in local equal-area
    # projection using a dense nearest line, not same-latitude longitude shifts.
    displacements=[]
    from shapely.geometry import Point
    for lat in (-39,-37,-35,-33,-31,-29,-27,-26):
        pt=transform(PROJECT,Point(arc_lon(lat,12.192),lat))
        displacements.append(dict(lat=lat,height40k_to_zero_nm=pt.distance(curves['h0_dt0'])/1852,
            bto_plus50us_nm=pt.distance(curves['h12.192_dt50'])/1852,
            bto_minus50us_nm=pt.distance(curves['h12.192_dt-50'])/1852,
            published_ref_distance_nm=pt.distance(ref)/1852))
    summary=dict(satellite_ecef_km=SAT,aircraft_satellite_slant_km=SLANT,
        bto_bias_us=BIAS*1e6,
        max_horizontal_heading_peak_to_peak_hz=max(r['horizontal_peak_to_peak_hz'] for r in bearing_rows),
        max_vertical_heading_spread_hz=max(r['descent_increment_heading_spread_hz'] for r in bearing_rows),
        displacements=displacements,
        within20nm_all_scenarios=[r['id'] for r in rows if r['inside_20nm_all_scenarios']],
        within20nm_some_scenarios=[r['id'] for r in rows if r['inside_20nm_some_scenarios']],
        limitations='Screening scenarios, not probability or new search bounds. Approximate rounded GES and ephemeris; no timing-bias recalibration, flight fit or post-burst travel. Projected nearest distances. Published reference-map residual may include different calibration/conventions; do not call it error without those inputs.')
    (out/'arc_sensitivity.json').write_text(json.dumps(summary,indent=2)+'\n')
    print(json.dumps(summary,indent=2))


if __name__=='__main__':
    import sys
    if '--test' in sys.argv:unittest.main(argv=[sys.argv[0]])
    else:run()
