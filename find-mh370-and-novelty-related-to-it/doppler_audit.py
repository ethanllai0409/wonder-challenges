"""Independent geometric audit of final-burst Doppler interpretations.

Python >=3.10, standard library only. No network access or private data.
See README.md for provenance, conventions and limits.
"""
import csv
import json
import math
from pathlib import Path
import random
import unittest

C = 299792458.0
F = 1646652500.0
K = F / C
DEG = math.pi / 180
OUT = Path(__file__).resolve().parent / "results"


def dot(a, b):
    return sum(x * y for x, y in zip(a, b))


def los(elevation, azimuth):
    """Unit vector towards satellite, local East/North/Up frame."""
    e, a = elevation * DEG, azimuth * DEG
    return math.cos(e) * math.sin(a), math.cos(e) * math.cos(a), math.sin(e)


def velocity(speed, descent, track):
    """3-D speed m/s; flight-path angle positive down; track clockwise N."""
    d, a = descent * DEG, track * DEG
    return (speed * math.cos(d) * math.sin(a),
            speed * math.cos(d) * math.cos(a), -speed * math.sin(d))


def cartesian_bfo(speed, descent, track, elevation=38.8, azimuth=321.6):
    """Aircraft-induced shift after exact horizontal compensation.

    Deliberately isolates the geometric issue: actual and compensation LOS
    coincide, and horizontal velocity is current, not frozen before descent.
    This is not a full satellite/ground-station BFO prediction.
    """
    v = velocity(speed, descent, track)
    u = los(elevation, azimuth)
    return K * (dot(v, u) - dot((v[0], v[1], 0), u))


def spherical_bfo(speed, descent, elevation=38.8):
    return -K * speed * math.sin(descent * DEG) * math.sin(elevation * DEG)


def published_eq2_residual(speed, descent, track, elevation=38.8, away=141.6):
    """Lyne (2024), Eq 2, subtracting its current horizontal component.

    'away' is the satellite-to-aircraft azimuth used in its plots. Use negative
    Doppler for receding velocity. Result exhibits its cos(track-away) factor.
    """
    e, d, delta = elevation * DEG, descent * DEG, (away-track) * DEG
    radial_away = speed * math.cos(e-d) * math.cos(delta)
    horizontal_away = speed * math.cos(d) * math.cos(e) * math.cos(delta)
    return -K * (radial_away - horizontal_away)


def exact_classical_shift(radial_towards):
    return F * radial_towards / (C-radial_towards)


def recovery_counterexample():
    """Two kinematic continuations of identical final observations.

    No assertion of Boeing performance. A constructive identifiability check:
    BFO observations before t=0 impose no post-t=0 controls or altitude.
    Start at a hypothesised 6 km altitude and 80 m/s downward speed.
    """
    h, down, horizontal = 6000.0, 80.0, 230.0
    unrecovered_time = h/down
    accel_up, final_down = 2.0, 5.0
    pullout_time = (down-final_down)/accel_up
    lost = (down+final_down)*pullout_time/2
    glide_time = (h-lost)/final_down
    return dict(assumptions="Kinematic examples only; not validated aircraft trajectories",
                initial_altitude_m=h, initial_descent_mps=down,
                horizontal_speed_mps=horizontal,
                continued_descent_time_s=unrecovered_time,
                continued_descent_range_km=horizontal*unrecovered_time/1000,
                recovery_upward_acceleration_mps2=accel_up,
                recovery_time_s=pullout_time, recovery_altitude_loss_m=lost,
                recovered_continuation_range_km=horizontal*(pullout_time+glide_time)/1000)


class Controls(unittest.TestCase):
    def test_vertical_dive_independent_of_heading(self):
        expected = -K*100*math.sin(38.8*DEG)
        for heading in range(0,360,15):
            self.assertAlmostEqual(cartesian_bfo(100,90,heading),expected,places=10)

    def test_level_flight_compensates(self):
        for heading in range(360):
            self.assertAlmostEqual(cartesian_bfo(230,0,heading),0,places=10)

    def test_cartesian_vs_spherical_random(self):
        rng=random.Random(370)
        for _ in range(10000):
            s,d,a,e,z=(rng.uniform(0,300),rng.uniform(-89,89),
                       rng.uniform(0,360),rng.uniform(0,90),rng.uniform(0,360))
            self.assertAlmostEqual(cartesian_bfo(s,d,a,e,z),spherical_bfo(s,d,e),places=9)

    def test_published_expression_cross_track_counterexample(self):
        self.assertAlmostEqual(published_eq2_residual(230,25,231.6),0,places=9)
        self.assertGreater(abs(cartesian_bfo(230,25,231.6)),300)

    def test_published_expression_alignment_positive_control(self):
        for angle in (0,5,15,25,60):
            self.assertAlmostEqual(published_eq2_residual(230,angle,141.6),
                                   cartesian_bfo(230,angle,141.6),places=9)

    def test_units_and_zero_elevation(self):
        self.assertAlmostEqual(spherical_bfo(.508,90,90),-2.790,delta=.002)
        self.assertEqual(spherical_bfo(100,90,0),0)


def run():
    OUT.mkdir(exist_ok=True)
    rows=[]
    for speed_kmh in (750,829,900):
        for d in (5,8,19,20,25,45,90):
            for heading in range(0,360,5):
                s=speed_kmh/3.6
                right=cartesian_bfo(s,d,heading)
                wrong=published_eq2_residual(s,d,heading)
                rows.append(dict(speed_kmh=speed_kmh,descent_deg=d,track_deg=heading,
                                 cartesian_hz=right,spherical_hz=spherical_bfo(s,d),
                                 equation2_hz=wrong,difference_hz=wrong-right))
    with (OUT/'doppler_grid.csv').open('w',newline='') as f:
        writer=csv.DictWriter(f,fieldnames=list(rows[0]))
        writer.writeheader(); writer.writerows(rows)
    s=829/3.6
    coefficient=K*math.sin(38.8*DEG)
    bounds=[]
    # Same deliberately conservative marginal intervals as Holland (2018),
    # but with the unrounded Doppler coefficient, in feet/minute.
    for name,obs,startup in [('warm_29',182,(0,0)),('warm_37',-2,(0,0)),
                              ('cold_29',182,(17,136)),('cold_37',-2,(17,130))]:
        low_bfo=obs-startup[1]-18
        high_bfo=obs-startup[0]+28
        bounds.append(dict(case=name,min_fpm=(260-high_bfo)/coefficient/.00508,
                           max_fpm=(280-low_bfo)/coefficient/.00508))
    summary=dict(grid_cases=len(rows),
        max_cartesian_spherical_difference_hz=max(abs(r['cartesian_hz']-r['spherical_hz']) for r in rows),
        at_829kmh_25deg=dict(correct_hz=spherical_bfo(s,25),
            eq2_aligned_hz=published_eq2_residual(s,25,141.6),
            eq2_cross_track_hz=published_eq2_residual(s,25,231.6),
            eq2_opposite_hz=published_eq2_residual(s,25,321.6)),
        hz_per_100_fpm=coefficient*.508,
        classical_nonlinearity_max_hz=max(abs(exact_classical_shift(v)-K*v) for v in range(-300,301)),
        descent_rate_marginal_scenarios=bounds,
        second_burst_262hz_descent_mps=262/coefficient,
        second_burst_262hz_descent_angle_829kmh_deg=math.asin(262/coefficient/s)/DEG,
        kinematic_counterexample=recovery_counterexample(),
        conclusion="The Eq 2 cross-track failure is geometric. Correct velocity coordinates agree. Neither control status nor crash position follows from two bursts alone.")
    (OUT/'doppler_summary.json').write_text(json.dumps(summary,indent=2)+'\n')
    print(json.dumps(summary,indent=2))


if __name__=='__main__':
    import sys
    if '--test' in sys.argv:
        unittest.main(argv=[sys.argv[0]])
    else:
        run()
