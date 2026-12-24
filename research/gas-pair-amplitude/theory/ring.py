"""Ring (random-phase) model of the electron gas: what a trial state keeps of the correlation energy
when its pair amplitude t(q; d, d') is a polynomial in the energies d of the two particle-hole pairs.
Order 0: pair function (J). Order 1: + backflow (B). Order 2: + correlated pair motion, dd' (T) and d^2+d'^2 (S)."""
import numpy as np, itertools
from numpy.polynomial.legendre import leggauss
ORDERS={'J':[(0,0)],'JB':[(0,0),(0,1)],'JBT':[(0,0),(0,1),(1,1)],'JBTS':[(0,0),(0,1),(1,1),(0,2)],
        'JBTS3':[(0,0),(0,1),(1,1),(0,2),(1,2),(0,3)]}
K=4
def channel(q,dim,n=40):
    """nodes x=k.qhat and weights of the allowed k (|k|<1<|k+q|), k_F=1"""
    lo=max(-1.0,-q/2); brk=[lo]
    if lo<1-q<1: brk.append(1-q)
    brk.append(1.0)
    X=[];W=[]; g,gw=leggauss(n); t=(g+1)/2
    for a,b in zip(brk[:-1],brk[1:]):
        X.append(a+(b-a)*t*t*(3-2*t)); W.append(gw/2*6*t*(1-t)*(b-a))
    x=np.concatenate(X); wx=np.concatenate(W)
    o=np.maximum(1-x*x,0); i=np.maximum(0,1-(x+q)**2)
    a=np.pi*(o-i) if dim==3 else 2*(np.sqrt(o)-np.sqrt(i))
    return x, np.maximum(a,0)*wx
GW=leggauss(60)
def exact(d,s2,v):
    """(1/pi) int_0^inf dw [ln(1+X)-X], X=2v sum s2 d/(d^2+w^2): correlation energy of the channels +q and -q"""
    t=(GW[0]+1)/2; d0=(d*s2).sum()/s2.sum()
    w=d0*t/(1-t); jw=GW[1]/2*d0/(1-t)**2
    X=2*v*(s2*d/(d*d+w[:,None]**2)).sum(1)
    f=np.where(X<1e-3,-X*X/2+X**3/3-X**4/4,np.log1p(X)-X)
    return (f*jw).sum()/np.pi

def project(d,s2,v):
    """the channel in the space spanned by s, s d, s d^2, s d^3, in units of the mean d"""
    s=np.sqrt(s2); n0=s2.sum(); dm=(d*s2).sum()/n0; x=d/dm
    P=np.array([s/np.sqrt(n0)*(x-1)**i for i in range(K)]).T
    U,S,_=np.linalg.svd(P,full_matrices=False); r=S>1e-9*S[0]; Q=np.zeros((len(d),K)); Q[:,:r.sum()]=U[:,r] if len(U[0])>=K else np.pad(U,((0,0),(0,K-len(U[0]))))[:,:K][:,np.pad(r,(0,K-len(r)))]
    dh=Q.T@(x[:,None]*Q)+np.diag((np.abs(Q).sum(0)==0)*1.0)
    return dm,v*n0/dm,dh,Q.T@(s/np.sqrt(n0)),Q.T@np.array([s/np.sqrt(n0)*x**i for i in range(K)]).T

def batch(G,D,S,R,terms):
    """lowest energies of the Gaussian pair states with T = sum c_a sym(s d^i, s d^j), all channels at once"""
    n=len(G); nt=len(terms)
    M=np.zeros((n,nt,K,K))
    for a,(i,j) in enumerate(terms):
        m=np.einsum('na,nb->nab',R[:,:,i],R[:,:,j]); M[:,a]=(m+m.transpose(0,2,1))/2
    # orthonormal matrices spanning the same space (drop what is dependent)
    U,s,_=np.linalg.svd(M.reshape(n,nt,-1).transpose(0,2,1)/np.linalg.norm(M,axis=(2,3))[:,None,:],full_matrices=False)
    M=(U*(s>1e-9*s[:,:1])[:,None,:]).transpose(0,2,1).reshape(n,nt,K,K)
    I=np.eye(K); g=G[:,None,None]
    D2=D+2*g*np.einsum('na,nb->nab',S,S)
    def fg(c):
        T=np.einsum('na,naij->nij',c,M); e=np.linalg.eigvalsh(T); bad=np.abs(e).max(1)>=1-1e-9
        T=np.where(bad[:,None,None],0,T)
        F=np.linalg.inv(I-T); Zi=np.linalg.inv(2*F-I)
        N=T@T@np.linalg.inv(I-T@T)
        E=2*np.einsum('nij,nji->n',D,N)+2*G*np.einsum('ni,nij,nj->n',S,T@F,S)
        A=F@(D2-Zi@D@Zi)@F
        return np.where(bad,np.inf,E),np.einsum('naij,nij->na',M,A)
    c=np.zeros((n,nt)); E,gr=fg(c); h=1e-6
    for it in range(60):
        H=np.stack([(fg(c+h*u)[1]-fg(c-h*u)[1])/(2*h) for u in np.eye(nt)],1); H=(H+H.transpose(0,2,1))/2
        ev,V=np.linalg.eigh(H); ev=np.maximum(np.abs(ev),1e-9*np.abs(ev).max(1)[:,None])
        st=-np.einsum('nij,nj->ni',V,np.einsum('nij,ni->nj',V,gr)/ev)
        a=np.ones(n); done=np.zeros(n,bool)
        for _ in range(40):
            E1,g1=fg(c+a[:,None]*st); ok=E1<=E+1e-14*np.abs(E); done=ok
            if ok.all(): break
            a=np.where(ok,a,a/2)
        a=np.where(done,a,0); E1,g1=fg(c+a[:,None]*st)
        dE=E-E1; c=c+a[:,None]*st; E,gr=E1,g1
        if np.max(dE/(G**2/(1+G)))<1e-11: break
    return E,np.einsum('na,naij->nij',c,M)

def solve(chan,orders=ORDERS):
    """chan: list of (d,s2,v,measure). Returns the energies and the profile over channels"""
    ex=np.array([m*exact(d,s2,v) for d,s2,v,m in chan])
    p=[project(d,s2,v) for d,s2,v,m in chan]; me=np.array([c[3] for c in chan])
    dm=np.array([a[0] for a in p]);G=np.array([a[1] for a in p]);D=np.array([a[2] for a in p]);S=np.array([a[3] for a in p]);R=np.array([a[4] for a in p])
    prof={'RPA':ex}
    for n,t in orders.items(): prof[n]=batch(G,D,S,R,t)[0]*dm*me
    return {k:v.sum() for k,v in prof.items()},prof

def kfermi(rs,dim,gs):
    return (9*np.pi/4*(2/gs))**(1/3)/rs if dim==3 else np.sqrt(2)*np.sqrt(2/gs)/rs
def infinite(rs,dim,zeta=0,nq=20,orders=ORDERS):
    """correlation energies per electron, Ha"""
    gs=2 if zeta==0 else 1; kf=kfermi(rs,dim,gs)
    dens=gs*kf**3/(6*np.pi**2) if dim==3 else gs*kf**2/(4*np.pi)
    g,gw=leggauss(nq); t=(g+1)/2; qs=[];js=[]
    for a,b in ((0,0.5),(0.5,2)):
        p=2 if a==0 else 1
        qs+=list(a+(b-a)*t**p); js+=list(gw/2*(b-a)*p*t**(p-1))
    qs+=list(2/(1-0.98*t)); js+=list(gw/2*2*0.98/(1-0.98*t)**2)
    ch=[]
    for q,j in zip(qs,js):
        x,w=channel(q,dim); keep=w>1e-14*w.max(); x=x[keep];w=w[keep]
        ch.append((kf**2*(q*q/2+q*x),gs*w*kf**dim/(2*np.pi)**dim,4*np.pi/(kf*q)**2 if dim==3 else 2*np.pi/(kf*q),
                   (4*np.pi*q*q if dim==3 else 2*np.pi*q)*kf**dim/(2*np.pi)**dim*j/2/dens))
    return solve(ch,orders)
def cell(N,rs,dim,zeta=0,qmax=9,orders=ORDERS):
    """closed-shell square or cube at the Gamma point, N electrons (both spins alike if zeta=0)"""
    gs=2 if zeta==0 else 1; n1=N//gs
    r=range(-6,7); ks=sorted(itertools.product(r,repeat=dim),key=lambda k:sum(a*a for a in k))[:n1]
    occ=set(ks); L=(4*np.pi/3*N)**(1/3)*rs if dim==3 else np.sqrt(np.pi*N)*rs; b=2*np.pi/L; Om=L**dim
    kk=np.array(ks); shells={}
    for q in itertools.product(range(0,qmax+1),repeat=dim):
        if 0<sum(a*a for a in q)<=qmax*qmax and list(q)==sorted(q):
            mult=len(set(itertools.permutations(q)))*2**sum(a>0 for a in q); shells[q]=mult
    ch=[]
    for q,m in shells.items():
        kq=kk+np.array(q); al=np.array([tuple(a) not in occ for a in kq])
        if not al.any(): continue
        q2=sum(a*a for a in q); d=b*b*(q2/2+kk[al]@np.array(q)); u,c=np.unique(np.round(d/b/b,6),return_counts=True)
        ch.append((u*b*b,gs*c.astype(float),(4*np.pi/(b*b*q2) if dim==3 else 2*np.pi/(b*np.sqrt(q2)))/Om,m/2/N))
    return solve(ch,orders)
def shares(o,orders=ORDERS): return {k:100*(1-o[k]/o['RPA']) for k in orders}
if __name__=='__main__':
    import sys,time
    for dim in (3,2):
        for z in (0,1):
            for rs in (0.1,1,5,20,100):
                t=time.time(); o,_=infinite(rs,dim,z)
                print('%dD zeta %d rs %5.1f RPA %.6f  missing %%: '%(dim,z,rs,o['RPA'])+' '.join('%s %.2f'%a for a in shares(o).items()),' %.1fs'%(time.time()-t),flush=True)
