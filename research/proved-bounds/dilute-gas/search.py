#!/usr/bin/env python3
"""Optimiser for the radial certificates (NOT part of the proof; check/replay.py does not use it).
Sequential linear programming on f = sum p_k exp(-q^2/4a_k), omega = sum o_m exp(-q^2/4b_m) and the majorant
Kb = (1-ETA) exp(-(r/tau)^p) + ETA exp(-MU r^2).  Units: rs = 1.   python3 search.py EPS OUT.json [ITER]"""
import os
os.environ["OPENBLAS_NUM_THREADS"]="1"
import numpy as np, sys, time, json
from scipy.optimize import linprog
from scipy.special import erfc
ETA,MU=1e-3,0.42
n=3/(4*np.pi); s4=np.sqrt(4*np.pi)
class Prob:
    def __init__(s,eps,a,b,ng=240):
        s.eps,s.a,s.b=eps,np.array(a),np.array(b); s.na,s.nb=len(a),len(b)
        s.r=r=np.concatenate([[0.005,0.01,0.02,0.03],np.linspace(0.05,0.55,20),np.linspace(0.57,3.0,ng),np.linspace(3.05,8,55) if ng<=300 else np.linspace(3.05,10,ng//4)])
        s.wt=np.minimum(np.exp(0.2*np.maximum(r*r-4,0)),1e5)
        aa=1/(1/s.a[:,None]+1/s.a[None]); bb=1/(1/s.b[:,None]+1/s.b[None]); ab=1/(1/s.a[:,None]+1/s.b[None])
        tail=r>2.8      # small relative margins in the tail, where the grid is coarse
        s.W=erfc(np.sqrt(aa)[...,None]*r)/r*np.where(tail,0.998,1); s.W0=2*np.sqrt(aa/np.pi)
        s.KK=(bb/np.pi)[...,None]**1.5*np.exp(-bb[...,None]*r*r)*np.where(tail,1.002,1); s.K0=(bb/np.pi)**1.5
        qq=np.linspace(0,16,320); wq=np.sqrt(0.05)
        def white(c,cut):
            X=np.exp(-qq[:,None]**2/(4*c))*wq; U,sv,V=np.linalg.svd(X,full_matrices=False); k=sv>cut*sv[0]; return V[k].T/sv[k]
        s.Ta,s.Tb=white(s.a,1e-6),white(s.b,1e-6)
        s.LL=s4*(ab/np.pi)[...,None]**1.5*np.exp(-ab[...,None]*r*r)
    def shape(s,v):
        tau,p=np.exp(v[0]),v[1]; r=s.r; u=(r/tau)**p
        A=(1-ETA)*np.exp(-u); lA=A*((p*u/r)**2-p*(p+1)*u/r**2); B=ETA*np.exp(-MU*r*r); lB=B*(4*MU**2*r*r-6*MU)
        Kb=A+B; return Kb,1/np.sqrt(1+Kb),0.25*(np.maximum(lA,0)+np.maximum(lB,0))/(1+Kb)
    def value(s,p,o):
        cl=-0.5*p@s.W0@p-n*np.pi*(p/s.a).sum(); G=0.5*n*s4*o.sum(); return cl+s.eps*G,cl,G
    def cons(s,p,o,v):
        Kb,g,C=s.shape(v); D=np.einsum('i,j,ijr->r',p,p,s.W); K=np.einsum('i,j,ijr->r',o,o,s.KK); L=np.einsum('i,j,ijr->r',p,o,s.LL)
        base=D-s.eps*n*s4*o.sum()*(1-g)-s.eps**2*C
        return np.concatenate([base*s.wt,(base-s.eps*g*L)*s.wt,(Kb-K)*s.wt,(Kb+K)*s.wt,[1-o@s.K0@o]])
    def jac(s,p,o,v):
        Kb,g,C=s.shape(v); nr=len(s.r); dD=2*np.einsum('j,ijr->ri',p,s.W); dK=2*np.einsum('j,ijr->ri',o,s.KK)
        Lp=np.einsum('j,ijr->ri',o,s.LL); Lo=np.einsum('i,ijr->rj',p,s.LL); z=np.zeros((nr,s.na)); e=s.eps
        base=np.hstack([dD,-e*n*s4*(1-g)[:,None]*np.ones(s.nb)])
        J=np.vstack([base,base-e*g[:,None]*np.hstack([Lp,Lo]),np.hstack([z,-dK]),np.hstack([z,dK]),np.concatenate([np.zeros(s.na),-2*s.K0@o])[None]])
        J*=np.concatenate([s.wt]*4+[[1.]])[:,None]; c0=s.cons(p,o,v); num=[]
        for k in range(2):
            h=1e-4; w=v.copy(); w[k]+=h; num.append((s.cons(p,o,w)-c0)/h)
        return c0,np.hstack([J,np.array(num).T])
    def run(s,p,o,v,it=40,tr=0.05,slack=2e-6,log=False,tmax=1e9):
        t0=time.time()
        for t in range(it):
            if time.time()-t0>tmax: break
            c0,J=s.jac(p,o,v); ka,kb=s.Ta.shape[1],s.Tb.shape[1]
            T=np.zeros((s.na+s.nb+2,ka+kb+2)); T[:s.na,:ka]=s.Ta; T[s.na:s.na+s.nb,ka:ka+kb]=s.Tb; T[-2:,-2:]=np.eye(2)
            gr=np.concatenate([-s.W0@p-n*np.pi/s.a,s.eps*0.5*n*s4*np.ones(s.nb),np.zeros(2)])@T; J=J@T
            act=c0<0.3; A=np.hstack([-J[act],-np.ones((act.sum(),1))]); b=c0[act]-slack
            Ae=np.concatenate([s.Ta.sum(0),np.zeros(kb+3)])[None]
            bd=[(-tr,tr)]*(ka+kb)+[(-tr,tr),(-4*tr,4*tr)]+[(0,None)]
            res=linprog(np.concatenate([-gr,[30.]]),A_ub=A,b_ub=b,A_eq=Ae,b_eq=[1-p.sum()],bounds=bd,method="highs")
            if res.x is None: tr*=0.5; continue
            d=res.x; D=T@d[:-1]; p1,o1,v1=p+D[:s.na],o+D[s.na:s.na+s.nb],v+D[s.na+s.nb:]
            v1[1]=np.clip(v1[1],2.05,8)
            merit=lambda p,o,v: s.value(p,o)[0]-30*max(0,(slack-s.cons(p,o,v)).max())
            m0,m1=merit(p,o,v),merit(p1,o1,v1); pred=gr@d[:-1]-30*d[-1]+30*max(0,(slack-c0).max())
            if m1>m0: p,o,v=p1,o1,v1; tr=min(tr*1.6,0.4) if m1-m0>0.5*pred else tr
            else: tr*=0.35
            if log and t%25==0: print(t,round(m0,6),round(m1,6),"tr %.1e"%tr,"minc %.1e"%s.cons(p,o,v).min(),np.round([np.exp(v[0]),v[1]],3),flush=True)
            if tr<1e-6 or pred<1e-7: break
        return p,o,v
    def barrier(s,p,o,v,t0=1e3,t1=3e7,fac=3.,log=False,tmax=60,pmin=0.02):
        """Newton log-barrier; needs a strictly feasible start.  Returns a strictly feasible point."""
        T0=time.time(); na,nb=s.na,s.nb; one=np.zeros(na+nb+2); 
        ka,kb=s.Ta.shape[1],s.Tb.shape[1]; T=np.zeros((na+nb+2,ka+kb+2)); T[:na,:ka]=s.Ta; T[na:na+nb,ka:ka+kb]=s.Tb; T[-2:,-2:]=np.eye(2)
        e1=np.zeros(na+nb+2); e1[:na]=1; q=T.T@e1; Q,_=np.linalg.qr(np.column_stack([q,np.eye(len(q))])); T=T@Q[:,1:len(q)]    # keeps sum p = 1
        x=np.concatenate([p,o,v]); nr=len(s.r); sp=lambda x:(x[:na],x[na:na+nb],x[na+nb:])
        def con(x):
            if not(2.05<x[-1]<8 and x[0]>pmin and x[-2]<0.3): return None
            c=np.concatenate([s.cons(*sp(x)),[x[0]-pmin]]); return c if c.min()>0 else None
        def jacv(x):
            c0,J=s.jac(*sp(x)); r=np.zeros(na+nb+2); r[0]=1; return np.append(c0,x[0]-pmin),np.vstack([J,r])
        def F(x,t):
            c=con(x); return np.inf if c is None else -t*s.value(*sp(x)[:2])[0]-np.log(c).sum()
        def grad(x,t):
            c,J=jacv(x); P=sp(x); gJ=np.concatenate([-s.W0@P[0]-n*np.pi/s.a,s.eps*0.5*n*s4*np.ones(nb),np.zeros(2)]); return -t*gJ-J.T@(1/c),c,J
        t=t0
        while True:
            for it in range(40):
                g0,c,J=grad(x,t); H=(J/c[:,None]).T@(J/c[:,None]); w=1/c; Kb,g,C=s.shape(sp(x)[2])
                wD=(w[:nr]+w[nr:2*nr])*s.wt; wL=w[nr:2*nr]*s.wt*s.eps*g; wK=(w[3*nr:4*nr]-w[2*nr:3*nr])*s.wt
                H[:na,:na]+=t*s.W0-2*np.einsum('r,ijr->ij',wD,s.W); H[na:na+nb,na:na+nb]+=-2*np.einsum('r,ijr->ij',wK,s.KK)+2*s.K0*w[4*nr]
                X=np.einsum('r,ijr->ij',wL,s.LL); H[:na,na:na+nb]+=X; H[na:na+nb,:na]+=X.T
                for k in (na+nb,na+nb+1):
                    h=1e-6; y=x.copy(); y[k]+=h; c2=con(y)
                    if c2 is None: h=-h; y=x.copy(); y[k]+=h
                    col=(grad(y,t)[0]-g0)/h; H[:,k]=col; H[k,:]=col
                Hr=T.T@H@T; gr=T.T@g0; Hr=(Hr+Hr.T)/2; ev,U=np.linalg.eigh(Hr); lam=np.maximum(np.abs(ev),1e-9*np.abs(ev).max()); d=-T@(U@((U.T@gr)/lam)); dec=-g0@d
                f0=F(x,t); a=1.
                while a>1e-12 and not F(x+a*d,t)<f0-1e-4*a*dec: a*=0.5
                if a<=1e-12: break
                x=x+a*d; x[:na]/=x[:na].sum()
                if con(x) is None: x=x-a*d; break
                if dec<1e-3 or time.time()-T0>tmax: break
            if log: print("t %.0e it %d J %.6f minc %.1e tau %.4f p %.3f %.1fs"%(t,it,s.value(*sp(x)[:2])[0],s.cons(*sp(x)).min(),np.exp(x[-2]),x[-1],time.time()-T0),flush=True)
            if t>=t1 or time.time()-T0>tmax: break
            t*=fac
        return sp(x)
A0=np.geomspace(0.62,18,10); B0=np.geomspace(1.0,14,9)
def start(a,b):
    q=np.linspace(0,14,300); from_ball=np.where(q<1e-3,1,3*(np.sin(q)-q*np.cos(q))/np.maximum(q,1e-9)**3)
    X=np.exp(-q[:,None]**2/(4*np.array(a))); Y=np.exp(-q[:,None]**2/(4*np.array(b)))
    A=np.vstack([X,1e4*np.ones(len(a)),1e-3*np.eye(len(a))]); p=np.linalg.lstsq(A,np.concatenate([from_ball,[1e4],np.zeros(len(a))]),rcond=None)[0]; p/=p.sum()
    t=0.5; w=(2*np.pi)**.75*t**1.5*np.exp(-q*q*t*t/4); A=np.vstack([Y,1e-3*np.eye(len(b))]); o=np.linalg.lstsq(A,np.concatenate([w,np.zeros(len(b))]),rcond=None)[0]
    return p,o
def save(path,eps,P,p,o,v):
    c=dict(eps=eps,a=[round(float(x),6) for x in P.a],b=[round(float(x),6) for x in P.b],p=[round(float(x),10) for x in p],o=[round(float(x),10) for x in o],tau=round(float(np.exp(v[0])),8),pw=round(float(v[1]),8),eta=ETA,mu=MU,J=float(P.value(p,o)[0]),cl=float(P.value(p,o)[1]),G=float(P.value(p,o)[2]))
    json.dump(c,open(path,'w'),indent=0)
RS=[100,90,86.6,80,70,60,50,40,30,20,15,10,110,125,200]
if __name__=="__main__":        # python3 search.py SEED SECONDS : continuation in rs with random restarts, polishing on a fine grid, repair with the strict check
    HERE=os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0,HERE+'/check'); import replay
    OUT=HERE+'/certs/'; a=np.round(A0,6); b=np.round(B0,6); rng=np.random.default_rng(int(sys.argv[1])); T0=time.time(); TMAX=float(sys.argv[2]); best={}
    def eps_of(r):
        e=round(r**-.5,6); return e if e*e*r<=1 else round(e-1e-6,6)
    for r in RS:
        f=OUT+'rs%g.json'%r
        if os.path.exists(f): c=json.load(open(f)); best[r]=(c['J'],(np.array(c['p']),np.array(c['o']),np.array([np.log(c['tau']),c['pw']])))
    def polish(P,y,t0,t1,tmax):
        p,o,v=y
        for sc in (.99999,.9999,.999,.99,.97,.9,.8,.65,.5,.3,.1):
            if P.cons(p,sc*o,v).min()>0: break
        else: return None
        try: y=P.barrier(p,sc*o,v,t0=t0,t1=t1,tmax=tmax)
        except Exception as e: return None
        return y if P.cons(*y).min()>0 else None
    def attempt(r,y,t0,jit=0.,coarse=True):
        P=Prob(eps_of(r),a,b,ng=300); p,o,v=[q.copy() for q in y]; v[0]+=jit*rng.normal()*0.05; v[1]=np.clip(v[1]+jit*rng.normal()*0.3,2.1,7); y=(p,o,v)
        if coarse:
            y=polish(P,y,t0,1e7,6)
            if y is None or (r in best and P.value(*y[:2])[0]<best[r][0]+3e-6): return
        P=Prob(eps_of(r),a,b,ng=900); y=polish(P,y,3e5 if coarse else 1e6,3e8,20)
        if y is None: return
        J=float(P.value(*y[:2])[0])
        for d in (1e-6,3e-6,1e-5,3e-5,1e-4,3e-4,1e-3):                       # repair: shrink omega until the strict check passes
            z=(y[0],y[1]*(1-d),y[2]); save('/tmp/_c.json',eps_of(r),P,*z)
            if replay.check(replay.load('/tmp/_c.json'),verbose=False)[0]: break
        else: print("   no repair",r,J,flush=True); replay.check(replay.load('/tmp/_c.json')); return
        J=float(P.value(*z[:2])[0])
        if r not in best or J>best[r][0]+1e-7:
            best[r]=(J,z); save(OUT+'rs%g.json'%r,eps_of(r),P,*z); print("%5g eps %.6f J %.6f floor %.7f tau %.4f p %.3f |p| %.0f |o| %.0f repair %.0e  %.0fs"%(r,eps_of(r),J,J/r,np.exp(y[2][0]),y[2][1],abs(y[0]).max(),abs(y[1]).max(),d,time.time()-T0),flush=True)
    if not best:
        P=Prob(eps_of(100),a,b)
        for tau,pw in ((.87,2.75),(.92,2.6),(.82,3.2)):
            p,o=start(a,b); o/=np.sqrt(o@P.K0@o)*1.0001; y=P.run(p,o,np.array([np.log(tau),pw]),it=50)
            for t0 in (2e5,): attempt(100,(y[0],0.9*y[1],y[2]),t0)
    for ch in (RS[:12],[100,110,125,200]):
        for q,r in zip(ch,ch[1:]):
            if q in best and (r not in best): attempt(r,best[q][1],3e5); attempt(r,best[q][1],1e6)
    k=int(sys.argv[1])
    while time.time()-T0<TMAX:
        r=RS[k%len(RS)]; k+=1; nb=[q for q in RS if q in best]; nb.sort(key=lambda q:abs(np.log(q/r))); src=nb[rng.integers(0,min(3,len(nb)))]
        attempt(r,best[src][1],10**rng.uniform(4.3,5.9),jit=rng.choice([0.3,1.]))
    print("end",{r:round(best[r][0],6) for r in best})
