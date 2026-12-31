import os; ROOT=os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
import sys; sys.path.insert(0,__import__('os').path.dirname(__import__('os').path.abspath(__file__)))
from opt2d import *
from scipy.optimize import linprog
C=ROOT+'/certs/rs%s.json'
B=np.array([1.4,2.2,3.2,4.6,6.6,9.5,13.5]); CC=np.round(np.geomspace(.2,5.5,11),6); DD=np.array([.25,.35,.5,.8,1.3,2.2]); nb,nc,nd=len(B),len(CC),len(DD); T0=time.time()
def initial(eps,rs,scale,tau,pw):
    c0=json.load(open(C%rs)); a=np.round(np.array(c0['a'])/scale**2,6); P=P2(eps,a,B,CC,DD); p=np.array(c0['p']); p[0]=max(p[0],.07); p[abs(p).argmax()]+=1-p.sum()
    o=np.zeros(nb); kb=4 if tau<.86 else 3; o[kb]=np.sqrt(2*np.pi/B[kb])*.999; v=np.array([np.log(tau),pw]); x=np.concatenate([p,o,np.zeros(nc),np.zeros(nd),v]); Kb,g,Cc=P.shape(v)
    D=np.einsum('i,j,ijr->r',p,p,P.W); base=D-eps**2*Cc; print("min base",(base*P.wt).min(),flush=True); E=np.einsum('i,j,ijr->r',p,p,P.EE); h=np.sqrt(2*np.pi*np.maximum(E,0))*(o@P.Oq); q=P.q; wt=P.wt[:,None]
    A=np.vstack([np.hstack([np.zeros((len(P.r),nc)),2*eps*n*(1-g)[:,None]*np.ones(nd)])*wt,np.hstack([eps*(g*P.LM).T,(2*eps*n*(1-g)[:,None]*np.ones(nd)+eps*(g*P.TM).T)])*wt,np.hstack([(q**1.5*P.Lq).T,np.zeros((len(q),nd))]),np.hstack([-(q**1.5*P.Lq).T,np.zeros((len(q),nd))])]); bb=np.concatenate([np.maximum(base,0)*P.wt*.98,np.maximum(base,0)*P.wt*.98,h*.98,h*.98])
    m=np.abs(A).max(1); kk=np.concatenate([P.r<5.5,P.r<5.5,q<11,q<11]); A=A[kk]/m[kk][:,None]; bb=bb[kk]/m[kk]; k2=bb<1e6; A=A[k2]; bb=bb[k2]
    R2=np.linspace(5.5,14,50); ex=np.exp(.2*R2*R2)[:,None]; TL=np.hstack([((CC/np.pi)*(4*CC-4*CC**2*R2[:,None]**2)*np.exp(-CC*R2[:,None]**2)),(DD/np.pi)*np.exp(-DD*R2[:,None]**2)])*ex; A=np.vstack([A,TL]); bb=np.append(bb,-1e-7*np.ones(50))
    r=linprog(-np.concatenate([np.zeros(nc),.5*(n-DD/np.pi)]),A_ub=A,b_ub=bb,bounds=[(0,40)]+[((-40,40) if x<3.3 else (0,0)) for x in CC[1:]]+[(0,10)]*nd,method='highs'); 
    print(r.status,r.message[:60]);
    if r.x is None: return P,None
    x[P.ix[2]:P.ix[4]]=r.x; return P,x
OUT=ROOT+'/certs2d/'; os.makedirs(OUT,exist_ok=True)
def save2(f,eps,P,x):
    p,o,l,t,v=P.split(x); r=lambda y:[round(float(z),10) for z in y]; J,cl,G=P.value(x)
    json.dump(dict(eps=eps,a=r(P.a),b=r(P.b),c=r(P.c),d=r(P.d),p=r(p),o=r(o),l=r(l),t=[max(z,0.) for z in r(t)],tau=round(float(np.exp(v[0])),8),pw=round(float(v[1]),8),eta=ETA,mu=MU,J=float(J),cl=float(cl),G=float(G)),open(f,'w'),indent=0)
def fit(eps,x,P,t0,t1,tmax):
    i=P.ix
    for sc in (.9999,.999,.99,.95,.9,.8,.6,.3,.1,.03,.01,.003):
        z=x.copy(); z[i[2]:i[4]]*=sc; z[i[2]]+=1e-7; z[i[3]:i[4]]=np.maximum(z[i[3]:i[4]],1e-10); y=P.cons(z)
        if y is not None and y.min()>0: return P.solve(z,t0=t0,t1=t1,tmax=tmax)
    print("   no feasible start",y.min(),y.argmin()); return None
if __name__=="__main__":
    done={}
    for rs2 in (75,50,40,30,20,10):
        eps=round(rs2**-.5,6)-1e-6; eps=round(eps,6); best=None
        for rs,scale,tau,pw in (('20',1.0,.95,3.),('20',1.08,.95,3.),('20',1.08,.85,3.),('20',1.0,.95,3.4)):
            P,x=initial(eps,rs,scale,tau,pw)
            if x is None: continue
            w=fit(eps,x,P,3e5,1e7,8)
            if w is None: continue
            J=P.value(w)[0]; print(rs2,scale,tau,"J %.6f cl %.5f G %.4f"%P.value(w),"tau %.3f p %.3f"%(np.exp(w[-2]),w[-1]),"%.0fs"%(time.time()-T0),flush=True)
            if best is None or J>best[0]: best=(J,w,P); save2(OUT+'rs%g.json'%rs2,eps,P,w)
