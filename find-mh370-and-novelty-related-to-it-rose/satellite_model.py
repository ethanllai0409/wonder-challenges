"""WGS84 independent R132/R133 replay. MIT, Rose 2026.

Satellite states: Ashton et al 2014 Table 4, identical to ATSB July 2015
Appendix G Table 3. AFC corrections: ATSB Appendix G Table 4. Actual
UTC epochs, cubic Hermite state interpolation, no longitude/latitude
conversion for the satellite. This checks model arithmetic, not trajectory truth.
"""
import json
import math
from pathlib import Path
import numpy as np
from pyproj import Geod,Transformer
from scipy.interpolate import CubicHermiteSpline

G=Geod(ellps='WGS84')
ECEF=Transformer.from_crs(4979,4978,always_xy=True)
FU,FD,C=1646652500.,3615152500.,299792458.
GES=np.array([-2368.8,4881.1,-3342.])*1000
NOMINAL=42164000*np.array([math.cos(math.radians(64.5)),math.sin(math.radians(64.5)),0])
# seconds from 2014-03-07 00:00 UTC, km, km/s; transcribed from primary table.
STATES=np.array([
 [59400,18122.9,38080.,828.5,.00216,-.00107,.06390],
 [60300,18124.8,38079.,884.2,.00212,-.00114,.05980],
 [60900,18126.1,38078.3,919.2,.00209,-.00118,.05693],
 [61500,18127.3,38077.6,952.5,.00206,-.00120,.05395],
 [66300,18136.7,38071.8,1148.5,.00188,-.00117,.02690],
 [70800,18145.1,38067.,1206.3,.00189,-.00092,-.00148],
 [74400,18152.1,38064.,1159.7,.00200,-.00077,-.02422],
 [78000,18159.5,38061.3,1033.8,.00212,-.00076,-.04531],
 [81600,18167.2,38058.3,837.2,.00211,-.00096,-.06331],
 [87000,18177.5,38051.7,440.,.00160,-.00151,-.08188],
 [87600,18178.4,38050.8,390.5,.00150,-.00158,-.08321]])
SPLINE=CubicHermiteSpline(STATES[:,0],STATES[:,1:4]*1000,STATES[:,4:7]*1000)
AFC=np.array([[59400,29.1],[60120,27.6],[60900,25.8],[61620,24.1],
 [66300,10.7],[70860,-.5],[74460,-1.5],[78060,-18.],
 [81660,-28.5],[87060,-37.7],[87540,-37.8]])
CHAIN=np.array([(96.2588488,6.3212479),(96.1360549,5.9292014),
 (96.0373041,5.5912504),(93.4815369,-3.2261681),(92.0682665,-10.666148),
 (91.0131541,-18.2075457),(90.1042145,-25.7083186),
 (88.4959735,-36.9014759),(88.2490388,-37.9504702)])
EPOCHS=np.array([66132,66327.421,66494.904,70862.906,74464.904,
                78086.905,81681.906,87059.928,87569.416])


def ecef(x,y,h):return np.asarray(ECEF.transform(x,y,h))


def velocity(x,y,track,speed,up=0):
    x,y,a=map(math.radians,[x,y,track])
    E=np.array([-math.sin(x),math.cos(x),0])
    N=np.array([-math.sin(y)*math.cos(x),-math.sin(y)*math.sin(x),math.cos(y)])
    U=np.array([math.cos(y)*math.cos(x),math.cos(y)*math.sin(x),math.sin(y)])
    return speed*(math.sin(a)*E+math.cos(a)*N)+up*U


def components(t,x,y,h,track,speed,up=0,bias=150):
    s=SPLINE(t);v=SPLINE(t,1)
    p=ecef(x,y,h);p0=ecef(x,y,0)
    av=velocity(x,y,track,speed,up);av0=velocity(x,y,track,speed)
    uplink=FU/C*np.dot(av-v,(s-p)/np.linalg.norm(s-p))
    compensate=-FU/C*np.dot(av0,(NOMINAL-p0)/np.linalg.norm(NOMINAL-p0))
    downlink=-FD/C*np.dot(v,(s-GES)/np.linalg.norm(s-GES))
    correction=float(np.interp(t,AFC[:,0],AFC[:,1]))
    return dict(uplink=float(uplink),compensate=float(compensate),downlink=float(downlink),
                correction=correction,bias=bias,bfo=float(uplink+compensate+downlink+correction+bias))


def point(t):
    k=min(len(EPOCHS)-2,max(0,int(np.searchsorted(EPOCHS,t,side='right'))-1))
    a,b=CHAIN[k:k+2];ta,tb=EPOCHS[k:k+2]
    track,_,d=G.inv(*a,*b)
    x,y,back=G.fwd(*a,track,d*(t-ta)/(tb-ta))
    return x,y,(back+180)%360,d/(tb-ta)


def early_nominal():
    ts=np.array([66334.461,66423.905,66424.405,66428.404,66485.904,66494.904])
    return ts,np.array([components(t,*point(t)[:2],10668,*point(t)[2:])['bfo'] for t in ts])


def main():
    out=Path(__file__).resolve().parent/'results';out.mkdir(exist_ok=True)
    ts,pred=early_nominal()
    observed=np.array([273,176,175,172,144,143])
    bt=[]
    for t,(x,y),nom in zip(EPOCHS[1:],CHAIN[1:],[12520,12480,11500,11740,12780,14540,18040,18400]):
        s=SPLINE(t);p=ecef(x,y,10668)
        bt.append(2e6/C*(np.linalg.norm(s-p)+np.linalg.norm(s-GES))-495679-nom)
    ctrl=[components(61620,102.79,5.27,h,a,867/3.6,bias=152.5)
          for h in [0,10668] for a in [0,25,50]]
    res=dict(early_times=ts.tolist(),early_predicted=pred.tolist(),
             early_measured=observed.tolist(),early_residuals=(observed-pred).tolist(),
             bto_residuals_us=bt,primary_table_controls=ctrl,
             first_call=components(67195.354,*point(67195.354)[:2],10668,*point(67195.354)[2:]),
             attribution='R132 chain; R133 target predictions. Independent equations and primary satellite/AFC tables.')
    (out/'satellite_replay.json').write_text(json.dumps(res,indent=2)+'\n')
    print(json.dumps(res,indent=2))


if __name__=='__main__':main()
