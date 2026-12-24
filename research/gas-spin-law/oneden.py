"""rs* from one density: gap and kinetic-energy difference of matched liquid and crystal cells. rs* = rs [2dT/(2dT-gap)]^2."""
import json,numpy as np
D='research/heg-periodic-fields/lattice/data/';S=json.load(open(D+'summary.json'));rng=np.random.default_rng(0)
half=lambda T,J:((T[0]+J[0])/2,np.hypot(T[1],J[1])/2)
fl3={60:(1116.3,5.8),75:(794.6,2.2),90:(621.2,1.3),100:(546.6,2.0),120:(421.5,1.4),140:(339.7,1.3)}
def last(f):
    o=json.load(open(D+f));o=o if isinstance(o,list) else o['steps'];return o[-1]
def show(c,r,cr,fl,n,d,g):
    cm=d*cr['params'][0]/(4*n*r*r)*1e6;s=cr['stats'];a,ea=half(s['T'],s['JF']);dT=a-cm-fl[0];e=np.hypot(ea,fl[1]);z=dT+e*rng.normal(size=4000);G=g[0]+g[1]*rng.normal(size=4000);q=r*(2*z/(2*z-G))**2
    print(f'{c} rs {r:3d}  crystal T {a-cm:7.1f} liquid T {fl[0]:7.1f}  dT {dT:6.1f}+-{e:.1f}  gap {g[0]:6.1f}+-{g[1]:.1f}  rs* {r*(2*dT/(2*dT-g[0]))**2:.1f}+-{q.std():.1f}   2dT rs^1.5 = {2*dT*r**1.5:.0f}')
for r in (20,25,27,30,34,37,40):
    f=last(('lowerfluid64_%d.json' if r<30 else 'bf64_%d.json')%r)['stats'];show('2D',r,last(('lowercrystal64_%d.json' if r<30 else 'crystal64_%d.json')%r),half(f['T'],f['JF']) if f['JF'][1]<20 else tuple(f['T']),64,2,S['tri'][str(r)]['gap'])
for r in fl3: show('3D',r,last('crystal54_%d.json'%r),fl3[r],54,3,S['bcc'][str(r)]['gap'])
