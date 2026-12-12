"""Joint, conditional acceleration bounds from the final BFO pair.

Do not mix independently selected marginal startup-offset bounds. This is a
conditional nuisance-parameter calculation, not a posterior or crash model.
"""
import itertools
import json
from math import sin,pi
from pathlib import Path
from scipy.optimize import linprog

K=1646652500/299792458
COEF=K*sin(38.8*pi/180)
DT=37.443-29.416
G=9.80665


def bound(heading_span=20,startup=True,nuisance=0):
    """heading_span bounds B2-B1 in Hz via independent same-width levels.

    Variables: baseline1, baseline2, oscillator1, oscillator2, error1, error2.
    'error' is predicted minus measured, as defined by Holland 2018.
    Startup offsets o1 in [17,136], o2 in [17,130] are coupled by
    0 <= o1-o2 <= 6. Warm no-drift case sets both to zero.
    """
    obj=[-1,1,-1,1,1,-1]
    bounds=[(260,260+heading_span)]*2+([(17,136),(17,130)] if startup else [(0,0)]*2)+[(-28,18)]*2
    constraints=[[0,0,1,-1,0,0],[0,0,-1,1,0,0]]
    rhs=[6,0]
    low=linprog(obj,A_ub=constraints,b_ub=rhs,bounds=bounds,method='highs')
    high=linprog([-x for x in obj],A_ub=constraints,b_ub=rhs,bounds=bounds,method='highs')
    assert low.success and high.success
    hzlo=184+low.fun-nuisance
    hzhi=184-high.fun+nuisance
    # Independent interval calculation. Both corners are feasible under the
    # coupled oscillator ranges above; the LP checks that claim explicitly.
    formula_low=184-heading_span-(6 if startup else 0)-46-nuisance
    formula_high=184+heading_span+46+nuisance
    assert abs(hzlo-formula_low)<1e-8 and abs(hzhi-formula_high)<1e-8
    return dict(heading_difference_bound_hz=heading_span,startup=startup,
        additional_difference_nuisance_hz=nuisance,
        implied_vertical_velocity_increase_hz=[hzlo,hzhi],
        descent_speed_increase_mps=[hzlo/COEF,hzhi/COEF],
        mean_downward_acceleration_mps2=[hzlo/COEF/DT,hzhi/COEF/DT],
        mean_downward_acceleration_g=[hzlo/COEF/DT/G,hzhi/COEF/DT/G],
        extremizer_low=low.x.tolist(),extremizer_high=high.x.tolist(),
        oscillator_drop_needed_for_zero_vertical_acceleration_min_hz=184-heading_span-46-nuisance)


def run():
    cases=[bound(20,False),bound(20,True),bound(25.4,True,2),bound(25.4,True,10),bound(0,True)]
    result=dict(coefficient_hz_per_mps=COEF,interval_seconds=DT,cases=cases,
        assumptions='Fixed 38.8 degree elevation; same baseline interval at both bursts; prior-flight error bounds hold; o1-o2 in [0,6] if startup applies. Extra nuisance terms are stress tests, not measured bounds.',
        interpretation='Positive change in downward velocity is kinematic acceleration. It does not identify the force, controls, fuel state or impact point. Unknown terminal anomalies could violate these assumptions.',
        provenance='Holland 2018 arXiv:1702.02432v3 Sections V-VI; timestamps 00:19:29.416 and 00:19:37.443 from published communications log.')
    out=Path(__file__).resolve().parent/'results'/'joint_bfo_bounds.json'
    out.write_text(json.dumps(result,indent=2)+'\n')
    print(json.dumps(result,indent=2))


if __name__=='__main__':run()
