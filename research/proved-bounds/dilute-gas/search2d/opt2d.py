import os; ROOT=os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
import os
os.environ["OPENBLAS_NUM_THREADS"]="1"
import numpy as np,sys,time,json
from scipy.special import erfc
sys.path.insert(0,ROOT)
ETA,MU=1e-3,0.42
n=1/np.pi
class P2:
    def __init__(s,eps,a,b,c,d,ng=300,nu=1.):
        s.eps=eps; s.a,s.b,s.c,s.d=[np.array(x,float) for x in (a,b,c,d)]; s.na,s.nb,s.nc,s.nd=map(len,(a,b,c,d)); s.ix=np.cumsum([0,s.na,s.nb,s.nc,s.nd])
        s.r=r=np.concatenate([[0.005,0.01,0.02,0.03],np.linspace(0.05,0.55,20),np.linspace(0.57,3.2,ng),np.linspace(3.25,8,55) if ng<=300 else np.linspace(3.25,8,200),np.linspace(8.3,13,20) if ng<=300 else np.linspace(8.05,13,100)])
        s.wt=np.minimum(np.exp(0.2*np.maximum(r*r-4,0)),1e5); s.q=q=np.concatenate([np.linspace(0.02,6,150),np.linspace(6.2,20,70),np.linspace(20.5,40,40)]) if ng<=300 else np.concatenate([np.linspace(0.01,6,400),np.linspace(6.03,20,400),np.linspace(20.2,42,120)])
        aa=1/(1/s.a[:,None]+1/s.a[None]); bb=1/(1/s.b[:,None]+1/s.b[None]); s.aa,s.bb=aa,bb; tail=r>2.8
        s.W=erfc(np.sqrt(aa)[...,None]*r)/r*np.where(tail,.998,1); s.W0=2*np.sqrt(aa/np.pi); s.Dh=2*np.sqrt(np.pi)/np.sqrt(aa)
        s.KK=(bb/np.pi)[...,None]*np.exp(-bb[...,None]*r*r)*np.where(tail,1.002,1); s.K0=bb/np.pi
        s.LM=(s.c/np.pi)[:,None]*(4*s.c[:,None]-4*s.c[:,None]**2*r*r)*np.exp(-s.c[:,None]*r*r); s.TM=(s.d/np.pi)[:,None]*np.exp(-s.d[:,None]*r*r)
        s.EE=erfc(q/(2*np.sqrt(aa))[...,None]); s.Oq=np.exp(-q*q/(4*s.b[:,None])); s.Lq=np.exp(-q*q/(4*s.c[:,None])); s.qs=np.exp(np.minimum(q*q*.05,30))
    def split(s,x): i=s.ix; return x[:i[1]],x[i[1]:i[2]],x[i[2]:i[3]],x[i[3]:i[4]],x[i[4]:]
    def shape(s,v):
        tau,p=np.exp(v[0]),v[1]; r=s.r; u=(r/tau)**p; A=(1-ETA)*np.exp(-u); lA=A*((p*u/r)**2-p*p*u/r**2); B=ETA*np.exp(-MU*r*r); lB=B*(4*MU**2*r*r-4*MU); Kb=A+B
        return Kb,1/np.sqrt(1+Kb),0.25*(np.maximum(lA,0)+np.maximum(lB,0))/(1+Kb)
    def value(s,x):
        p,o,l,t,v=s.split(x); cl=-0.5*p@s.W0@p-0.5*n*p@s.Dh@p; G=0.5*(n*t.sum()-(t*s.d).sum()/np.pi); return cl+s.eps*G,cl,G
    def gradJ(s,x):
        p,o,l,t,v=s.split(x); return np.concatenate([-s.W0@p-n*s.Dh@p,np.zeros(s.nb+s.nc),s.eps*0.5*(n-s.d/np.pi),np.zeros(2)])
    def cons(s,x,jac=False):
        p,o,l,t,v=s.split(x); Kb,g,C=s.shape(v); e=s.eps; r=s.r
        D=np.einsum('i,j,ijr->r',p,p,s.W); K=np.einsum('i,j,ijr->r',o,o,s.KK); LT=l@s.LM+t@s.TM; base=D-2*e*n*t.sum()*(1-g)-e*e*C
        E=np.einsum('i,j,ijr->r',p,p,s.EE); w=o@s.Oq; Lq=l@s.Lq; q=s.q; 
        if E.min()<=0: return None
        h=np.sqrt(2*np.pi*E); c=[base*s.wt,(base-e*g*LT)*s.wt,(Kb-K)*s.wt,(Kb+K)*s.wt,[1-o@s.K0@o],(h*w-q**1.5*Lq)*s.qs,(h*w+q**1.5*Lq)*s.qs,w*s.qs,t]
        c=np.concatenate(c)
        if not jac: return c
        nr=len(r); m=s.ix[4]+2; i=s.ix; J=np.zeros((len(c),m)); dD=2*np.einsum('j,ijr->ri',p,s.W); dK=2*np.einsum('j,ijr->ri',o,s.KK); wt=s.wt[:,None]
        for k in (0,1): J[k*nr:(k+1)*nr,:i[1]]=dD*wt; J[k*nr:(k+1)*nr,i[3]:i[4]]=(-2*e*n*(1-g)*s.wt)[:,None]
        J[nr:2*nr,i[2]:i[3]]-=(e*g*s.LM*s.wt).T; J[nr:2*nr,i[3]:i[4]]-=(e*g*s.TM*s.wt).T
        J[2*nr:3*nr,i[1]:i[2]]=-dK*wt; J[3*nr:4*nr,i[1]:i[2]]=dK*wt; J[4*nr,i[1]:i[2]]=-2*s.K0@o; z=4*nr+1; nq=len(q)
        dE=2*np.einsum('j,ijr->ri',p,s.EE); a1=(np.pi/h*w*s.qs)[:,None]*dE
        for k,sg in ((0,-1),(1,1)): J[z+k*nq:z+(k+1)*nq,:i[1]]=a1; J[z+k*nq:z+(k+1)*nq,i[1]:i[2]]=(h*s.qs*s.Oq).T; J[z+k*nq:z+(k+1)*nq,i[2]:i[3]]=sg*(q**1.5*s.qs*s.Lq).T
        J[z+2*nq:z+3*nq,i[1]:i[2]]=(s.qs*s.Oq).T; J[z+3*nq:,i[3]:i[4]]=np.eye(s.nd)
        for k in range(2):
            y=x.copy(); y[i[4]+k]+=1e-6; J[:,i[4]+k]=(s.cons(y)-c)/1e-6
        return c,J
    def solve(s,x,t0=1e3,t1=1e7,fac=3.,tmax=30,log=False,pmin=.05):
        T0=time.time(); i=s.ix; m=i[4]+2; e1=np.zeros(m); e1[:s.na]=1
        def white(M,cut=1e-7): U,sv,V=np.linalg.svd(M,full_matrices=False); k=sv>cut*sv[0]; return V[k].T/sv[k]
        qq=np.linspace(0,16,320); blocks=[white(np.exp(-qq[:,None]**2/(4*s.a))),white(np.exp(-qq[:,None]**2/(4*s.b))),white(qq[:,None]**1.5*np.exp(-qq[:,None]**2/(4*s.c))),np.eye(s.nd),np.eye(2)]
        k=sum(b.shape[1] for b in blocks); T=np.zeros((m,k)); a0=b0=0
        for b in blocks: T[a0:a0+b.shape[0],b0:b0+b.shape[1]]=b; a0+=b.shape[0]; b0+=b.shape[1]
        q=T.T@e1; Q,_=np.linalg.qr(np.column_stack([q,np.eye(k)])); T=T@Q[:,1:k]
        def con(x):
            if not(2.05<x[-1]<8 and x[0]>pmin and x[-2]<0.35 and x[i[2]]>0): return None
            c=s.cons(x); return None if c is None or not c.min()>0 else np.concatenate([c,[x[0]-pmin,x[i[2]],.35-x[-2],x[-1]-2.05,8-x[-1]]])
        def F(x,t): c=con(x); return np.inf if c is None else -t*s.value(x)[0]-np.log(c).sum()
        def grad(x,t):
            c,J=s.cons(x,True); u=np.zeros((5,m)); u[0,0]=1; u[1,i[2]]=1; u[2,-2]=-1; u[3,-1]=1; u[4,-1]=-1; c=np.append(c,[x[0]-pmin,x[i[2]],.35-x[-2],x[-1]-2.05,8-x[-1]]); J=np.vstack([J,u]); return -t*s.gradJ(x)-J.T@(1/c),c,J
        t=t0; nr=len(s.r); nq=len(s.q)
        while True:
            for it in range(40):
                g0,c,J=grad(x,t); JJ=J/c[:,None]; H=JJ.T@JJ; w=1/c; p,o,l,tt,v=s.split(x); wD=(w[:nr]+w[nr:2*nr])*s.wt; wK=(w[3*nr:4*nr]-w[2*nr:3*nr])*s.wt
                H[:i[1],:i[1]]+=t*(s.W0+n*s.Dh)-2*np.einsum('r,ijr->ij',wD,s.W); H[i[1]:i[2],i[1]:i[2]]+=-2*np.einsum('r,ijr->ij',wK,s.KK)+2*s.K0*w[4*nr]
                z=4*nr+1; wq=(w[z:z+nq]+w[z+nq:z+2*nq])*s.qs; E=np.einsum('i,j,ijr->r',p,p,s.EE); h=np.sqrt(2*np.pi*E); om=o@s.Oq; Ep=np.einsum('j,ijr->ir',p,s.EE)
                H[:i[1],:i[1]]-=np.einsum('r,ijr->ij',wq*om*2*np.pi/h,s.EE)-np.einsum('r,ir,jr->ij',wq*om*(2*np.pi)**2/h**3,Ep,Ep); X=np.einsum('r,ir,jr->ij',wq*2*np.pi/h,Ep,s.Oq); H[:i[1],i[1]:i[2]]-=X; H[i[1]:i[2],:i[1]]-=X.T
                for k in (m-2,m-1):
                    hh=1e-6; y=x.copy(); y[k]+=hh
                    if con(y) is None: hh=-hh; y=x.copy(); y[k]+=hh
                    if con(y) is None: continue
                    col=(grad(y,t)[0]-g0)/hh; H[:,k]=col; H[k,:]=col
                Hr=T.T@H@T; Hr=(Hr+Hr.T)/2; ev,U=np.linalg.eigh(Hr); lam=np.maximum(np.abs(ev),1e-9*np.abs(ev).max()); dx=-T@(U@((U.T@(T.T@g0))/lam)); dec=-g0@dx; f0=F(x,t); al=1.
                while al>1e-12 and not F(x+al*dx,t)<f0-1e-4*al*dec: al*=.5
                if al<=1e-12: break
                x=x+al*dx
                if dec<1e-3 or time.time()-T0>tmax: break
            if log: print("t %.0e it %d J %.6f cl %.5f G %.4f tau %.4f p %.3f T0 %.3f %.1fs"%(t,it,*s.value(x),np.exp(x[-2]),x[-1],s.split(x)[3].sum(),time.time()-T0),flush=True)
            if t>=t1 or time.time()-T0>tmax: break
            t*=fac
        return x
def start2(P,cert):
    c=json.load(open(cert)); p=np.array(c['p']); qq=np.linspace(0,14,300); Y=np.exp(-qq[:,None]**2/(4*P.b)); b=4.4; tgt=np.sqrt(2*np.pi*.97/b)*np.exp(-qq**2/(4*b))
    o=np.linalg.lstsq(np.vstack([Y,1e-4*np.eye(P.nb)]),np.concatenate([tgt,np.zeros(P.nb)]),rcond=None)[0]; l=np.zeros(P.nc); l[0]=1e-6; return np.concatenate([p,o,l,1e-6*np.ones(P.nd),[np.log(.95),2.6]])
if __name__=="__main__":
    eps=float(sys.argv[1]); c0=json.load(open(ROOT+'/certs/rs100.json')); P=P2(eps,c0['a'],np.round(np.geomspace(1,14,8),6),np.round(np.geomspace(.3,7,9),6),np.round(np.geomspace(.3,2.5,5),6)); x=start2(P,ROOT+'/certs/rs100.json')
    c=P.cons(x); print("start min",c.min(),c.argmin(),len(P.r),P.value(x)); x=P.solve(x,log=True,t0=float(sys.argv[2]),tmax=float(sys.argv[3])); print(P.value(x),[np.round(y,2) for y in P.split(x)]); np.save('/tmp/x2d_%s.npy'%sys.argv[1],x)
