"""O-34: isolate value of derived curvature a=2/(d+4) in neutral Gaussian spectral kernel.
Own implementation from formula in heg-periodic-fields README @98e6197 (read as text).
F(a)=A-a*B, A=sum_q c_q z (|rho_q|^2-N), B=sum_q c_q z^2 (|rho_q|^2-N),
c_q = -(1+r/20)*t/r*(d)/n/q^(d-1)*erfc(2 sqrt(t) q/r)*exp(-z), z=q^2/4,
t = pi*26*50^2/(2*5382.305237705831)*(r/50)^1.5  (inherited constants, wavelength.py)
Shells: one per +- pair, q<=6, spacing coords L=(4pi N/3)^(1/d) [3D] ; 2D L=sqrt(pi N).
Gram: ideal-gas Var(|rho_q|^2-N)=N(N-1), cross-shell 0 (approx; ratio cancels N(N-1)).
Linear response: fitting only scale s along F(a) when optimum direction is F(a*)
captures cos^2(angle_G(F(a),F(a*))) of max gain. Loss=Gmax*(1-cos^2).
"""
import json, math
from itertools import product
from math import pi, sqrt, exp, erfc

def shells(d,N):
    L=(4*pi*N/3)**(1/3) if d==3 else sqrt(pi*N)
    k=2*pi/L; m=int(6/k); out=[]
    for v in product(range(-m,m+1),repeat=d):
        if v>(0,)*d and sum(x*x for x in v)*k*k<=36:
            out.append(sqrt(sum(x*x for x in v))*k)
    return L,k,out

def gram(d,N,r):
    L,k,qs=shells(d,N)
    t=pi*26*50**2/(2*5382.305237705831)*(r/50)**1.5
    GA=GB=GAB=0.0; rows={}
    for q in qs:
        z=q*q/4
        c=-(1+r/20)*t/r*d/N/q**(d-1)*erfc(2*sqrt(t)*q/r)*exp(-z)
        A,B=c*z,c*z*z
        GA+=A*A; GB+=B*B; GAB+=A*B
        key=round(q,6); rows[key]=rows.get(key,0)+1
    return dict(L=L,k=k,nmodes=len(qs),t=t,GA=GA,GB=GB,GAB=GAB,
                rho=GAB/sqrt(GA*GB), shells={str(kk):vv for kk,vv in sorted(rows.items())})

def cos2(g,a,astar):
    # F(a)=A-aB
    num=g['GA']-(a+astar)*g['GAB']+a*astar*g['GB']
    da=g['GA']-2*a*g['GAB']+a*a*g['GB']
    db=g['GA']-2*astar*g['GAB']+astar*astar*g['GB']
    return num*num/(da*db)

# derivation check: S'(0)/G = -(h+1)+a(h+1)(h+2), h=d/2
for d in (2,3):
    h=d/2; a=2/(d+4)
    assert abs(-(h+1)+a*(h+1)*(h+2))<1e-15
print("zero-curvature a=2/(d+4) verified algebraically d=2,3")

gains={30:0.45,40:1.36,60:6.31,70:17.96,80:31.95,90:44.00}  # V-087 fitted-scale gains, muHa/e
ses={90:0.58}
res={}
for r in (30,40,60,70,80,90):
    g=gram(3,14,r); a0=2/7
    # a-range where loss < 0.58 (rs90 SE) and <10% gain, assuming a*=a0, Gmax=gain/cos2(=gain)
    def loss(a): return gains[r]*(1-cos2(g,a,a0))
    grid=[i/1000 for i in range(-1000,2001)]
    ok=[a for a in grid if loss(a)<0.58]
    ok10=[a for a in grid if loss(a)<0.10*gains[r]]
    res[r]=dict(**{kk:g[kk] for kk in ('L','k','nmodes','t','rho')},
                resid_frac_B_given_A=1-g['rho']**2,
                loss_a0_vs_astar_a0=0.0, loss_a_eq_0=loss(0.0), loss_a_eq_1_3=loss(1/3),
                loss_a_eq_0p5=loss(0.5), loss_a_eq_neg_a0=loss(-a0),
                a_range_loss_lt_0p58=[min(ok),max(ok)] if ok else None,
                a_range_loss_lt_10pct=[min(ok10),max(ok10)] if ok10 else None,
                gain=gains[r])
    print(r, {kk:(round(vv,4) if isinstance(vv,float) else vv) for kk,vv in res[r].items()})
# reverse: if true a*=0, how much would a=2/7 lose at rs90?
g=gram(3,14,90)
print("rs90 if a*=0, loss using a=2/7 (frac of Gmax):",1-cos2(g,2/7,0.0))
print("rs90 if a*=0.5, loss using a=2/7 frac:",1-cos2(g,2/7,0.5))
# 2D sanity N=26 rs20, a=1/3
g2=gram(2,26,20); print("2D 26/20 rho",g2['rho'],"loss a=0 vs 1/3 frac",1-cos2(g2,0,1/3))
json.dump(res,open('results.json','w'),indent=1)

# --- robustness: Monte Carlo Gram on uniform configs (exact cross-shell) ---
import numpy as np
def mc_gram(d,N,r,ncfg=4000,seed=1):
    rng=np.random.default_rng(seed); L,k,qs=shells(d,N)
    # rebuild indices
    m=int(6/k); idx=[v for v in product(range(-m,m+1),repeat=d) if v>(0,)*d and sum(x*x for x in v)*k*k<=36]
    idx=np.array(idx,float); q=np.linalg.norm(idx,axis=1)*k; z=q*q/4
    t=pi*26*50**2/(2*5382.305237705831)*(r/50)**1.5
    c=-(1+r/20)*t/r*d/N/q**(d-1)*np.array([erfc(2*sqrt(t)*qq/r) for qq in q])*np.exp(-z)
    X=rng.random((ncfg,N,d))*L
    ph=np.exp(1j*k*np.einsum('vnd,md->vnm',X,idx))  # cfg,N,mode
    rho=ph.sum(1); dens=np.abs(rho)**2-N
    A=dens@(c*z); B=dens@(c*z*z)
    G=np.cov(np.stack([A,B]))
    return G, G[0,1]/sqrt(G[0,0]*G[1,1])
for r in (30,90):
    G,rho=mc_gram(3,14,r)
    print(f"MC uniform 14/{r} rho={rho:.4f} (shell approx {gram(3,14,r)['rho']:.4f})")
# S(q)-weighted sensitivity: Var dens ~ (N S(q))^2-ish, S=q^2/(q^2+q0^2), q0=1,2
def gram_S(d,N,r,q0):
    L,k,qs=shells(d,N); t=pi*26*50**2/(2*5382.305237705831)*(r/50)**1.5
    GA=GB=GAB=0
    for q in qs:
        z=q*q/4; c=-(1+r/20)*t/r*d/N/q**(d-1)*erfc(2*sqrt(t)*q/r)*exp(-z)
        S=q*q/(q*q+q0*q0); w=S*S
        GA+=w*(c*z)**2; GB+=w*(c*z*z)**2; GAB+=w*c*z*c*z*z
    return GAB/sqrt(GA*GB)
for q0 in (0.5,1,2,4):
    print("S-weighted rho rs90 q0",q0,round(gram_S(3,14,90,q0),4))
