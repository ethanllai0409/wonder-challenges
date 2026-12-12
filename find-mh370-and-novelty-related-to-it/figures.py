"""Create shareable research figures from local reproducible outputs."""
import csv
import json
import os
from pathlib import Path
ROOT=Path(__file__).resolve().parent
os.environ.setdefault('MPLCONFIGDIR',str(ROOT/'.mpl-cache'))
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from doppler_audit import cartesian_bfo,published_eq2_residual
from site_distance_audit import closest,SLANT,C

OUT=ROOT/'results'
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':10,
                     'axes.spines.top':False,'axes.spines.right':False})

fig,ax=plt.subplots(figsize=(9,5.3),layout='constrained')
h=np.arange(361)
ax.plot(h,[cartesian_bfo(829/3.6,25,a) for a in h],color='#1c7668',lw=2.8,label='Cartesian vector projection + current horizontal compensation')
ax.plot(h,[published_eq2_residual(829/3.6,25,a) for a in h],color='#b6503b',lw=2.3,label='Literal published Eq 2, same horizontal subtraction')
ax.axhline(0,color='#777',lw=.8)
ax.axvline(231.6,color='#aaa',ls=':',lw=1)
ax.set(xlim=(0,360),xticks=range(0,361,60),xlabel='Aircraft track (degrees clockwise from north)',
       ylabel='Descent-related frequency shift (Hz)',title='A vertical velocity cannot acquire a horizontal-heading cosine')
ax.legend(loc='upper left',frameon=False,fontsize=9)
fig.text(.01,-.045,'Illustrative geometry: 829 km/h total speed, 25° descent, 38.8° satellite elevation, satellite bearing 321.6°.\nThis isolates aircraft-motion geometry; it is not a complete BFO prediction or a reconstructed MH370 trajectory.',fontsize=8,color='#555')
fig.savefig(OUT/'doppler_geometry.png',dpi=170,bbox_inches='tight')
plt.close(fig)

data=list(csv.DictReader((OUT/'site_distance_scenarios.csv').open()))
fig,axes=plt.subplots(1,2,figsize=(10,4.9),layout='constrained',sharey=True)
for ax,name,label in zip(axes,('R4_hole6','R4_hole7'),('Northern records check\n33.87390°S, 94.45410°E','Southern records check\n37.94154°S, 87.82790°E')):
    for dt,color in ((-50,'#4078aa'),(0,'#333333'),(50,'#cc8650')):
        group=[r for r in data if r['site']==name and int(r['timing_offset_us'])==dt]
        group.sort(key=lambda r:float(r['altitude_ft']))
        # Recompute dense curves: absolute signed distance has a real cusp
        # where the locus crosses a site, between coarse scenario nodes.
        heights=np.linspace(0,40,81)
        distances=[abs(closest(float(group[0]['lat']),float(group[0]['lon']),
                    float(h)*.3048,SLANT+C*dt*1e-6/2)[0])/1852 for h in heights]
        ax.plot(heights,distances,label=f'BTO offset {dt:+d} µs',color=color)
        ax.scatter([float(r['altitude_ft'])/1000 for r in group],
                   [abs(float(r['signed_arc_distance_nm'])) for r in group],s=12,color=color)
    ax.axhline(20,color='#b24b40',ls='--',lw=1.2,label='Illustrative 20 NM screen')
    ax.set(xlabel='Assumed altitude (thousand feet)',title=label,xticks=range(0,41,10),ylim=(0,27))
axes[0].set_ylabel('Geodesic distance to scenario arc (nautical miles)')
axes[0].legend(fontsize=8,loc='upper right',frameon=False)
fig.suptitle('Sensitivity of geographic context for the two R4 record-check sites',fontsize=13)
fig.text(.01,-.045,'WGS84 range geometry, corrected BTO 18,400 µs and calibration bias -495,679 µs; published rounded satellite/GES states.\nThe offsets and 20 NM cutoff are sensitivity tests, not confidence bounds or impact probabilities. No search coverage is inferred.',fontsize=8,color='#555')
fig.savefig(OUT/'arc_site_sensitivity.png',dpi=170,bbox_inches='tight')
plt.close(fig)

cases=json.loads((OUT/'joint_bfo_bounds.json').read_text())['cases'][:4]
fig,ax=plt.subplots(figsize=(9,4.5),layout='constrained')
labels=['No startup drift; 20 Hz heading span','Coupled startup; 20 Hz heading span',
        'Coupled; 25.4 Hz heading span; ±2 Hz extra','Coupled; 25.4 Hz heading span; ±10 Hz extra']
for i,c in enumerate(cases):
    lo,hi=c['mean_downward_acceleration_g']
    ax.plot([lo,hi],[i,i],color='#347c88',lw=6,solid_capstyle='round')
    ax.text(hi+.02,i,f'{lo:.3f}–{hi:.3f} g',va='center',fontsize=9)
ax.set(yticks=range(4),yticklabels=labels,xlim=(0,1.2),xlabel='Conditional mean downward kinematic acceleration / g',
       title='Joint oscillator treatment prevents incompatible endpoint combinations')
ax.invert_yaxis();ax.axvline(0,color='#aaa',lw=1)
fig.text(.01,-.06,'Published prior-flight nuisance bounds are assumed to hold; constant 38.8° elevation, 184 Hz change in 8.027 s.\nThese are conditional optimization extrema, not probabilities, measured forces, fuel state, pilot intent or impact bounds.',fontsize=8,color='#555')
fig.savefig(OUT/'joint_bfo_bounds.png',dpi=170,bbox_inches='tight')
plt.close(fig)
