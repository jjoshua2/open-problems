"""Referee program 3: direct test of the local bound W(R)=V+(eps^2/2) sum_i (div_i A_i-|A_i|^2) >= N*floor (units rs=1, Ha/rs).
Own code: Ewald sum with own kappa, fields t_i by plain q-sums, weights S_i by image sums; cells from the benchmark's unit vectors.
Also tests: identity (1), Schur step (4), div A by finite differences, classical crystal energies, Hartree-Fock of sc_14.
usage: ref_local.py conv | ref_local.py certs/rs100.json seconds [scale_eps]"""
import sys,json,math,time,itertools
import numpy as np
from scipy.special import erfc
from scipy.optimize import minimize
pi=math.pi
UNIT={"sc":np.eye(3),"bcc":np.array([[-.5,.5,.5],[.5,-.5,.5],[.5,.5,-.5]]),"fcc":np.array([[0,.5,.5],[.5,0,.5],[.5,.5,0]]),"rect-3x3x2":np.diag([3.,3,2]),
      "square":np.eye(2),"triangular":np.array([[1,0],[.5,math.sqrt(3)/2]])}
def cell(lat,N):
    A=UNIT[lat]; dim=len(A); om=N*(4*pi/3 if dim==3 else pi); return A*(om/abs(np.linalg.det(A)))**(1/dim)
def lattice(A,cut):
    """all vectors m.A with length <= cut"""
    B=2*pi*np.linalg.inv(A).T; mm=[int(cut*np.linalg.norm(b)/(2*pi))+1 for b in B]
    m=np.stack(np.meshgrid(*[np.arange(-k,k+1) for k in mm],indexing="ij"),-1).reshape(-1,len(A)); v=m@A; return v[(v**2).sum(1)<=cut*cut]
class Ew:
    def __init__(s,A,kappa=None):
        s.A=A; s.dim=len(A); s.om=abs(np.linalg.det(A)); s.k=kappa or 2.2/s.om**(1/s.dim); B=2*pi*np.linalg.inv(A).T
        diam=sum(np.linalg.norm(a) for a in A)/2; s.R=lattice(A,6.2/s.k+diam); G=lattice(B,2*s.k*6.2); g=np.sqrt((G**2).sum(1)); s.G=G[g>1e-9]; g=g[g>1e-9]
        if s.dim==3: s.w=4*pi/s.om*np.exp(-g*g/4/s.k**2)/g**2; s.bg=pi/s.k**2/s.om
        else: s.w=2*pi/s.om*erfc(g/2/s.k)/g; s.bg=2*math.sqrt(pi)/s.k/s.om
        r=np.sqrt((s.R**2).sum(1)); r=r[r>1e-9]; s.xi=(erfc(s.k*r)/r).sum()+s.w.sum()-2*s.k/math.sqrt(pi)-s.bg; s.Ai=np.linalg.inv(A)
    def V(s,x):
        N=len(x); e=N*s.xi/2-N*(N-1)/2*s.bg
        i,j=np.triu_indices(N,1); d=x[i]-x[j]; f=d@s.Ai; d=(f-np.round(f))@s.A
        for q in d: r=np.sqrt(((q+s.R)**2).sum(1)); e+=(erfc(s.k*r)/r).sum()
        ph=x@s.G.T; rho2=np.cos(ph).sum(0)**2+np.sin(ph).sum(0)**2; return e+.5*(s.w*(rho2-N)).sum()
class Local:
    def __init__(s,path,A,N,scale=1.0):
        c=json.load(open(path)); p=c["p"]; j=max(range(len(p)),key=lambda i:abs(p[i])); p[j]+=1-math.fsum(p); s.c=c; s.dim=len(A); s.A=A; s.N=N; s.eps=c["eps"]*scale
        s.om=abs(np.linalg.det(A)); s.n=N/s.om; s.ew=Ew(A); a,b,o=map(np.array,(c["a"],c["b"],c["o"])); p=np.array(p); al=a[:,None]*a/(a[:,None]+a); pp=np.outer(p,p); s.al,s.pp=al.ravel(),pp.ravel()
        w0=(pp*2*np.sqrt(al/pi)).sum(); B=2*pi*np.linalg.inv(A).T; Q=lattice(B,2*math.sqrt(33/(1/a.max()+1/b.max())) if s.dim==3 else 2*math.sqrt(36*max(c["c"]))); q=np.sqrt((Q**2).sum(1)); Q=Q[q>1e-9]; s.Q=Q; q=q[q>1e-9]; s.q=q
        q2=q*q; f=(p*np.exp(-q2[:,None]/4/a)).sum(1); om=(o*np.exp(-q2[:,None]/4/b)).sum(1); s.Kq=om**2
        if s.dim==3: s.Lq=math.sqrt(4*pi)*f*om; s.L0=math.sqrt(4*pi)*o.sum(); s.wq=4*pi*f*f/q2; D0=2*pi*(p/a).sum(); s.gain=s.eps*(1-1/N)*s.n*s.L0/2
        else:
            l,cc,t,dd=map(np.array,(c["l"],c["c"],c["t"],c["d"])); s.Lq=q2*(l*np.exp(-q2[:,None]/4/cc)).sum(1); s.L0=0.; s.wq=2*pi/q*(s.pp*erfc(q[:,None]/2/np.sqrt(s.al))).sum(1); D0=2*math.sqrt(pi)*(pp/np.sqrt(al)).sum()
            R=lattice(A,14.); T0=(t*dd/pi*np.exp(-dd*(R**2).sum(1)[:,None])).sum(); s.gain=s.eps/2*(s.n*t.sum()-T0)
        s.cl=-w0/2-s.n*D0/2; s.floor=s.cl+s.gain; s.R=lattice(A,10.+sum(np.linalg.norm(v) for v in A)/2); s.Ai=np.linalg.inv(A)
    def fields(s,x):
        """t_i, div_i t_i, S_i, grad_i S_i, Lap_i S_i"""
        N=s.N; e=np.exp(1j*(x@s.Q.T)); rho=e.conj().sum(0); z=e*rho*s.Lq/s.om; t=np.real((1j*z/s.q**2)@s.Q); div=-np.real(z.sum(1))+s.Lq.sum()/s.om
        c=s.c; T,P,H,M=c["tau"],c["pw"],c["eta"],c["mu"]; dim=s.dim; S=np.ones(N); gS=np.zeros((N,dim)); lS=np.zeros(N); R0=s.R[(s.R**2).sum(1)>1e-12]; r=np.sqrt((R0**2).sum(1)); S+=((1-H)*np.exp(-(r/T)**P)+H*np.exp(-M*r*r)).sum()
        for i in range(N):
            for j in range(N):
                if i==j: continue
                d=x[i]-x[j]; f=d@s.Ai; d=(f-np.round(f))@s.A; v=d+s.R; r2=(v**2).sum(1); r=np.sqrt(r2); u=(r/T)**P; e1=(1-H)*np.exp(-u); e2=H*np.exp(-M*r2)
                S[i]+=(e1+e2).sum(); gS[i]+=((-P*u/r2*e1-2*M*e2)[:,None]*v).sum(0); lS[i]+=(e1/r2*(P*P*u*u-P*(P-1)*u-(dim-1)*P*u)+e2*(4*M*M*r2-2*dim*M)).sum()
        return t,div,S,gS,lS
    def Afield(s,x):
        t,div,S,gS,lS=s.fields(x); return S[:,None]**-.5*t/s.eps-gS/S[:,None]/4
    def W(s,x):
        t,div,S,gS,lS=s.fields(x); g=S**-.5; gg=-.5*S[:,None]**-1.5*gS; lnl=-.5*(lS/S-(gS**2).sum(1)/S**2); A=g[:,None]*t/s.eps-gS/S[:,None]/4
        return s.ew.V(x)+s.eps**2/2*(((gg*t).sum(1)+g*div)/s.eps+lnl/2-(A**2).sum(1)).sum()
    def excess(s,x): return s.W(x)/s.N-s.floor
    def identity(s,x):
        """right side of (1): D pairs + q sum + N cl + self images"""
        D=lambda r:(s.pp*erfc(np.sqrt(s.al)*r[:,None])).sum(1)/r; e=s.N*s.cl; r=np.sqrt((s.R**2).sum(1)); e+=s.N/2*D(r[r>1e-9]).sum()
        for i in range(s.N):
            for j in range(i): d=x[i]-x[j]; f=d@s.Ai; d=(f-np.round(f))@s.A; e+=D(np.sqrt(((d+s.R)**2).sum(1))).sum()
        rho2=abs(np.exp(1j*(x@s.Q.T)).sum(0))**2; return e+.5/s.om*(s.wq*rho2).sum(), (s.wq*rho2).sum()/s.om
def crystal(lat,cryst,m):
    """crystal points in a cell; returns lattice name of the cell, positions"""
    pr={"sc":[[0,0,0]],"bcc":[[0,0,0],[.5,.5,.5]],"fcc":[[0,0,0],[0,.5,.5],[.5,0,.5],[.5,.5,0]],"sq":[[0,0]],"tri":[[0,0]]}[cryst]; dim=len(pr[0])
    b=(np.array(list(itertools.product(range(m),repeat=dim)))[:,None,:]+np.array(pr)).reshape(-1,dim)/m; return b@cell(lat,len(b))
def conv():
    for nm,x,A in (("bcc 2 in sc cell",crystal("sc","bcc",1),cell("sc",2)),("bcc 16 in sc cell",crystal("sc","bcc",2),cell("sc",16)),("bcc 8 in bcc cell",crystal("bcc","sc",2),cell("bcc",8)),("bcc 1",np.zeros((1,3)),cell("bcc",1)),("fcc 4 in sc cell",crystal("sc","fcc",1),cell("sc",4)),
                   ("triangular 9",crystal("triangular","tri",3),cell("triangular",9)),("square 4",crystal("square","sq",2),cell("square",4))):
        print(nm,"E*rs/N = %.8f  other kappa %.8f"%(Ew(A).V(x)/len(x),Ew(A,3.1/abs(np.linalg.det(A))**(1/len(A))).V(x)/len(x)))
    # Hartree-Fock of closed shells at rs=1 and 10, against hf.mjs values quoted in verifier/tests/test_continuum.py
    for lat,nu,nd,rs,ref in (("sc",7,7,1.,(0.6065343288241165,1.1209128677543463,-0.14923020092833214,-0.7302966760037951)),("fcc",65,65,30.,(-0.01474758424137146,0.0012048430867346418,-0.010057510155696942,-0.011789834344818324)),
                             ("bcc",27,0,5.,(-0.04659037571243336,0.07562097778273431,-0.062482736449716546,-0.11945723409090227)),("triangular",13,13,10.,(-0.055584770720247444,0.00515161949604985,-0.03904393377900418,-0.04338491287458624)),("square",45,45,30.,(-0.019651777611229437,0.000551610232729072,-0.016337523008869537,-0.007731729670177944))):
        A=cell(lat,nu+nd)*rs; dim=len(A); N=nu+nd; om=abs(np.linalg.det(A)); K=lattice(2*pi*np.linalg.inv(A).T,8./rs); K=K[np.argsort((K**2).sum(1),kind="stable")]; T=((K[:nu]**2).sum()+(K[:nd]**2).sum())/2; X=0
        for m in (nu,nd):
            for i in range(m): d2=((K[:m]-K[i])**2).sum(1); d2=d2[d2>1e-12]; X-=(4*pi/d2 if dim==3 else 2*pi/np.sqrt(d2)).sum()/om/2
        xi=Ew(A).xi; print("HF",lat,nu,nd,rs,"E/N %.12f (ref %.12f) T/N %.12f (%.12f) X/N %.12f (%.12f) xi %.12f (%.12f)"%((T+X)/N+xi/2,ref[0],T/N,ref[1],X/N,ref[2],xi,ref[3]))
def test(path,sec,scale):
    rng=np.random.default_rng(12345); dim=2 if "2d" in path else 3; low=(9,"");t0=time.time()
    def say(*a): print(*a,flush=True)
    L=Local(path,cell("sc" if dim==3 else "square",5),5,scale); x=rng.random((5,dim))@L.A; rhs,q=L.identity(x); t,div,S,gS,lS=L.fields(x); h=1e-4; dv=0; J=np.zeros(5)
    for i in range(5):
        for k in range(dim): y=x.copy(); y[i,k]+=h; z=x.copy(); z[i,k]-=h; J[i]+=(L.Afield(y)[i,k]-L.Afield(z)[i,k])/2/h
    A_=L.Afield(x); say(path.split("/")[-2:],"scale",scale,"floor(N=5)=%.8f"%L.floor); say(" identity (1): Ewald %.10f formula %.10f | W %.9f with finite-difference div A %.9f | Schur: %.6f >= %.6f"%(L.ew.V(x),rhs,L.W(x),L.ew.V(x)+L.eps**2/2*(J-(A_**2).sum(1)).sum(),q,((t**2).sum(1)/S).sum()))
    def note(v,s):
        nonlocal low
        if v<low[0]: low=(v,s)
    cr=[("sc","sc",2),("sc","bcc",1),("sc","fcc",1),("bcc","sc",2),("fcc","sc",2),("sc","bcc",2)] if dim==3 else [("square","sq",2),("square","sq",3),("triangular","tri",2),("triangular","tri",3),("triangular","tri",4)]
    for lat,k,m in cr: x=crystal(lat,k,m)+.013; L=Local(path,cell(lat,len(x)),len(x),scale); v=L.excess(x); note(v,"crystal %s in %s N=%d"%(k,lat,len(x))); say(" crystal %s in %s cell N=%d: V/N %.6f W/N %.6f floor %.6f excess %.6f"%(k,lat,len(x),L.ew.V(x)/len(x),L.W(x)/len(x),L.floor,v))
    lats=("sc","bcc","fcc","rect-3x3x2") if dim==3 else ("square","triangular")
    for N in (2,3,4,7,14):
        for lat in lats:
            L=Local(path,cell(lat,N),N,scale); r=[];pz=[]
            for _ in range({2:60,3:40,4:25,7:10,14:3}[N]):
                x=rng.random((N,dim))@L.A; r.append(L.excess(x)); y=x.copy()
                for i in range(0,N-1,2): u=rng.normal(size=dim); y[i+1]=y[i]+u/np.linalg.norm(u)*rng.uniform(.3,2.6)
                pz.append(L.excess(y))
            note(min(r),"random %s N=%d"%(lat,N)); note(min(pz),"pairs %s N=%d"%(lat,N)); say(" %s N=%d smallest excess: random %.5f pairs %.5f (%.0fs)"%(lat,N,min(r),min(pz),time.time()-t0))
    k=0; best=(9,"")
    while time.time()-t0<sec:
        N=(2,3,4,2,3,5)[k%6]; lat=lats[(k//2)%len(lats)]; k+=1; L=Local(path,cell(lat,N),N,scale); x=(rng.random((N,dim))@L.A).ravel(); left=max(2,sec-(time.time()-t0)); t1=time.time()
        def fun(y):
            if time.time()-t1>min(left,25): raise TimeoutError
            v=L.excess(y.reshape(N,dim)); fun.b=min(fun.b,v); return v
        fun.b=9
        try: minimize(fun,x,method="L-BFGS-B",options=dict(maxiter=60,eps=1e-6))
        except TimeoutError: pass
        note(fun.b,"minimised %s N=%d"%(lat,N)); best=min(best,(fun.b,"%s N=%d"%(lat,N)))
    say(" minimisations:",k,"best",best); say(" SMALLEST EXCESS %.6f  %s"%low)
if __name__=="__main__":
    if sys.argv[1]=="conv": conv()
    else: test(sys.argv[1],float(sys.argv[2]),float(sys.argv[3]) if len(sys.argv)>3 else 1.0)
