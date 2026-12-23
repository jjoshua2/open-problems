import numpy as np
from math import erf, exp, sqrt, pi
# units: r in rs, cusp slope a=1 (ratios only). Lc = half cell, N=74 2D: L=sqrt(pi N)=15.25, Lc=7.6
Lc=7.6; a=1.0
def poly(r):
    x=np.minimum(r/Lc,1.0); return a*Lc/3*(1-(1-x)**3), a*(1-x)**2, -2*a/Lc*(1-x)
def expo(r,ell):
    return a*ell*(1-np.exp(-r/ell)), a*np.exp(-r/ell), -a/ell*np.exp(-r/ell)
def erff(r,ell):
    from scipy.special import erf as erfv
    return a*ell*sqrt(pi)/2*erfv(r/ell), a*np.exp(-(r/ell)**2), -2*a*r/ell**2*np.exp(-(r/ell)**2)
forms={
 'poly Lc=7.6': (lambda r: poly(r), a*Lc/3),
 'exp ell=Lc/3 (matched Uinf)': (lambda r: expo(r,Lc/3), a*Lc/3),
 'erf ell=Lc/(3 sqrtpi/2) (matched Uinf)': (lambda r: erff(r,Lc/(3*sqrt(pi)/2)), a*Lc/3),
 'exp ell=1': (lambda r: expo(r,1.0), a*1.0),
 'erf ell=1': (lambda r: erff(r,1.0), a*sqrt(pi)/2),
 'erf ell=0.5': (lambda r: erff(r,0.5), a*0.5*sqrt(pi)/2),
}
rs=[0.1,0.5,1,2,4,7.6]
for name,(f,Uinf) in forms.items():
    print(f"\n{name}  Uinf={Uinf:.3f}")
    for r in rs:
        u,up,upp=f(np.array([float(r)]))
        # pair local energy (relative coord, a=1/(d-1) => use d=2, potential 1/r in these units scaled by 1/rs? ratio only): eloc=-(upp+up/r+up^2)+1/r
        el=-(upp[0]+up[0]/r+up[0]**2)+1.0/r
        print(f" r={r:4.1f} u={u[0]:.3f} u'/a={up[0]:.4f} u''={upp[0]:+.4f} eloc_pair={el:+.4f} tailU={Uinf-u[0]:.3f}")
    # moments of tail: int (Uinf-u) r^{d-1} dr d=2,3 ; and int_{2}^inf u' dr
    r=np.linspace(0,60,600001); u,up,upp=f(r)
    for d in (2,3):
        M=np.trapz((Uinf-u)*r**(d-1),r)
        print(f"  tail moment d={d}: {M:.3f}")
    print(f"  int_2^inf u'dr = {Uinf-f(np.array([2.0]))[0][0]:.3f}   u'(2)/a={f(np.array([2.0]))[1][0]:.4f}")

print("\nscan ell: weighted RMS pair-eloc deviation, w=r*g(r), g=1-exp(-r^2), r<8")
r=np.linspace(0.01,8,4000); w=r*(1-np.exp(-r**2)); w/=w.sum()
for name,fn in [('poly',lambda r:poly(r)),('exp',lambda r:expo(r,ell)),('erf',lambda r:erff(r,ell))]:
    for ell in ([None] if name=='poly' else [0.5,0.75,1,1.5,2,3]):
        u,up,upp=fn(r); el=-(upp+up/r+up**2)+1/r
        print(name,ell,f"mean={np.sum(w*el):+.3f} rms_dev={sqrt(np.sum(w*(el-np.sum(w*el))**2)):.3f} Uinf={u[-1]:.3f}")
