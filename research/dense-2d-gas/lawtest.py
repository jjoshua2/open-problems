"""One set of pair and backflow laws for every size and density.
Charge and spin channels follow Gaskell's form, W = -1/S0 + sqrt(1/S0^2 + g 8 rs/kappa^3), kappa = q rs, with g+ = c0 + c1/(1+(kappa/k0)^4), g- = d0 + d1/(1+(kappa/k1)^4);
backflow is rs A exp(-b r/rs), one A and b for each spin pairing. Each of the ten numbers is linear in rs, read from the training cells only.
python3 lawtest.py fit CELL=STATE ... ; python3 lawtest.py test CELL ... (energy with nothing refitted)"""
import sys, json, numpy as np, eg, dense
from laws import law, shells, s0
from scipy.optimize import least_squares
def G(k,t): return t[0]+t[1]/(1+(k/t[2])**4)
def eta(g,s,x):
    z=x*g.rs/g.Lc; return [np.where(z<1,(z-1)**3*sum((s['eta']/eg.etascale(g))[k][l]*z**l for l in range(8)),0)/g.rs for k in (0,1)]
def read(cell,f):
    g=dense.gas(cell); s=dict(np.load(f)); k,S,W,gp,Ws,gm=law(g,s,6); w=1/np.sqrt(k); x=np.linspace(.1,.8*g.Lc/g.rs,40); h=eta(g,s,x)
    a=least_squares(lambda t:w*(G(k,t)-gp),[.6,.5,2.2]).x; b=least_squares(lambda t:w*(G(k,t)-gm),[-.33,.2,1.3],bounds=([-1,-1,.3],[1,1,5])).x
    r=[a,b]
    for q,t0 in zip(h,([.03,.8],[.35,1.2])): r.append(least_squares(lambda t:x*(t[0]*np.exp(-t[1]*x)-q),t0,bounds=([-1,.4],[2,4])).x)
    return g.rs,np.concatenate(r)
def build(cell,t):
    g=dense.gas(cell); L=g.L; M=shells(14); q=2*np.pi/L*np.sqrt((M**2).sum(1)); k=q*g.rs; S=s0(g.n,M); rho=g.n/L**2; u=[]
    for p in (t[:3],t[3:6]): z=G(k,p); u.append(-(-1/S+np.sqrt(np.maximum(1/S**2+z*8*g.rs/k**3,0)))/(2*rho))
    ax=(np.arange(48)+.5)/48*L/2; X,Y=np.meshgrid(ax,ax); X,Y=X.ravel(),Y.ravel(); r=np.hypot(X,Y); C=lambda a,b:np.cos(2*np.pi*a*X/L)*np.cos(2*np.pi*b*Y/L)
    def star(m): a,b=m; return 4*C(a,b)/(2 if b==0 else 1) if a==b or b==0 else 4*C(a,b)+4*C(b,a)
    F=lambda m:(2*C(m[0],0)+2*C(0,m[0])) if m[1]==0 else star(m)
    T=[sum(v*F(m) for v,m in zip(c,M))/L**2 for c in u]; ts,to=T[0]+T[1],T[0]-T[1]
    e=(M**2).sum(1); low=np.unique(e)[:8]; sh=np.array([sum(F(m) for m in M[e==l]) for l in low])       # pair function of one shell strength
    x=r/g.Lc; cut=np.where(x<1,(x-1)**3,0); pol=np.array([cut*(1+3*x)]+[cut*x**l for l in range(2,9)])
    B=dense.TB[:8,:8]; P=B.T@pol; one=np.ones_like(r); Z=0*P; ws=np.r_[np.sqrt(np.minimum(r,g.rs)/g.rs)]
    A=np.concatenate([np.r_[P,Z,sh,sh,[one],[0*one]],np.r_[Z,P,sh,-sh,[0*one],[one]]],1)*np.r_[ws,ws]
    y=np.r_[ts+cut*g.Lc*x/3,to+cut*g.Lc*x]*np.r_[ws,ws]; sc=np.sqrt((A**2).sum(1)); c=np.linalg.lstsq((A/sc[:,None]).T,y,rcond=1e-6)[0]/sc; print(cell,'pair fit residual',np.std(c@A-y).round(6),'of',np.std(y).round(4))
    s=dense.start(g); s['c'][1:9]=B@c[:8]; s['c'][9:17]=B@c[8:16]; s['c'][17:33]=c[16:32]
    z=(np.arange(400)+.5)/400; cz=(z-1)**3; pe=dense.TB[len(dense.FREE):len(dense.FREE)+8,len(dense.FREE):len(dense.FREE)+8].T@np.array([cz*z**l for l in range(8)])
    for j,(a,b) in enumerate((t[6:8],t[8:10])): d=np.linalg.lstsq((pe*z).T,z*g.rs*a*np.exp(-b*z*g.Lc/g.rs)*(1-z**4)**3,rcond=1e-6)[0]; s['eta'][j]=dense.TB[len(dense.FREE):len(dense.FREE)+8,len(dense.FREE):len(dense.FREE)+8]@d*eg.etascale(g)
    return g,s
if __name__=='__main__':
    np.set_printoptions(precision=3,suppress=True,linewidth=170)
    if sys.argv[1]=='fit':
        R=[read(*a.split('=')) for a in sys.argv[2:]]; rs=np.array([r[0] for r in R]); Th=np.array([r[1] for r in R])
        for r in R: print('rs',r[0],r[1])
        co=np.linalg.lstsq(np.c_[np.ones_like(rs),rs],Th,rcond=None)[0]; json.dump(co.tolist(),open('law.json','w')); print('at rs 0',co[0]); print('slope  ',co[1])
    else:
        co=np.array(json.load(open('law.json')))
        for cell in sys.argv[2:]:
            g=dense.gas(cell); g,s=build(cell,co[0]+co[1]*g.rs); np.savez('law_'+cell+'.npz',**s); X=dense.warm(g,s,128,7,.12,8); A,a=dense.sample(g,s,X,40 if g.n<50 else 8,7,.12,8,2,False); print(cell,'law state E %.1f +- %.1f sd %.0f acc %.2f'%(*dense.stat(A['E']),a),flush=True)
