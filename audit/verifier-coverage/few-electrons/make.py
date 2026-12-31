"""The lowest level of one valence electron (three-point grid, 80,000 points to 60 bohr) and its log psi as spline knots."""
import sys,json; sys.path.insert(0,'path/to/verifier')
import numpy as np
from scipy.integrate import solve_ivp
from scipy.interpolate import CubicSpline
from scipy.optimize import brentq
from qrec_verify import atoms as A, ecp as E, instance as I
# log-derivative form: psi = exp(f(r)), f'' + 2 f' / r + f'^2 = 2 (V - E), regular at 0, matched to the decaying side
def run(name):
    d=I.load(name); m=A.molecule_of(d); t=dict(m.potentials)[0]; z=float(m.charges[0])
    ch=t['channels']; terms=ch['local']+ch.get('0',[])
    def V(r):
        v=-z/r+sum(c*r**p*np.exp(-a*r*r) for p,a,c in terms)
        if 'polarization' in t: al,w=t['polarization']; v-=al/2*(1-np.exp(-(r/w)**2))**4/r**4
        return v
    M=2.0
    def out(e,dense=False):
        r0=1e-4; g0=2*(V(r0)-e)*r0/3
        return solve_ivp(lambda r,y:[y[1],2*(V(r)-e)-2*y[1]/r-y[1]**2],(r0,M),[0.0,g0],method='DOP853',rtol=1e-13,atol=1e-14,dense_output=dense)
    def inn(e,dense=False):
        R=60.0; k=np.sqrt(-2*e)
        return solve_ivp(lambda r,y:[y[1],2*(V(r)-e)-2*y[1]/r-y[1]**2],(R,M),[0.0,-k+(z/k-1)/R],method='DOP853',rtol=1e-13,atol=1e-14,dense_output=dense)
    f=lambda e: out(e).y[1,-1]-inn(e).y[1,-1]
    e0=float(sys.argv[2]) if len(sys.argv)>2 else -0.19
    lv=E.atom_levels(z,t,1,1.0)/1.002
    e=brentq(f,lv-3e-4,lv+3e-4,xtol=1e-13)
    a,b=out(e,True),inn(e,True); shift=a.y[0,-1]-b.y[0,-1]; k=np.sqrt(-2*e)
    h=0.01; tk=np.arange(0,int(np.arcsinh(400/0.3)/h)+1)*h; r=0.3*np.sinh(tk)
    y=np.where(r<=1e-4,a.y[0,0],0.0)
    s=(r>1e-4)&(r<=M); y[s]=a.sol(r[s])[0]
    s=(r>M)&(r<=60); y[s]=b.sol(r[s])[0]+shift
    s=r>60; y[s]=shift-k*(r[s]-60)+(z/k-1)*np.log(r[s]/60)
    from scipy.interpolate import make_interp_spline, PPoly
    c=PPoly.from_spline(make_interp_spline(tk,y,k=5)); keep=np.diff(c.x)>0; br=c.x[:-1][keep]; c=c.c[:,keep]
    # quintic pieces between the knots; the not-a-knot ends join the first and the last three cells
    full=np.zeros((6,len(tk)-1)); from scipy.interpolate import PPoly as Q; g=Q(c,np.r_[br,tk[-1]]); dv=[g.derivative(m)(tk[:-1]) if m else g(tk[:-1]) for m in range(6)]
    import math; c=np.array([dv[m]/math.factorial(m) for m in range(5,-1,-1)])
    np.savez(name.split('/')[1]+'.npz',c=c,h=np.array([h])); json.dump({'instance':name,'energy':e},open(name.split('/')[1]+'.exact.json','w')); print(name,e,flush=True)
run(sys.argv[1])
