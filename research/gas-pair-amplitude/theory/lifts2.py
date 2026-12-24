"""What is left of the ring amplitude after the smooth ingredients (J, B, pair motion) took their best share."""
from lifts import *
from scipy.optimize import minimize
def energy(T,d,g,v):
    # collective basis: T matrix symmetrised with weights; E(T)=2Tr(dN)+2v s^T(N+M)s, two real modes
    n=len(d); w=np.sqrt(g); I=np.eye(n); N=T@T@np.linalg.inv(I-T@T); M=T@np.linalg.inv(I-T@T)
    return 2*(d*np.diag(N)).sum()+2*v*w@(N+M)@w
def best(d,g,v,terms):
    w=np.sqrt(g); X=[(np.outer(d**i,d**j)+np.outer(d**j,d**i))/2*np.outer(w,w) for i,j in terms]; X=[x/np.linalg.norm(x) for x in X]
    T0=riccati(d,g,v)*np.outer(w,w); A=np.array([x.ravel() for x in X]).T; c0=np.linalg.lstsq(A,T0.ravel(),rcond=None)[0]*0.7
    def f(c):
        T=sum(a*x for a,x in zip(c,X))
        return energy(T,d,g,v) if np.abs(np.linalg.eigvalsh(T)).max()<1-1e-9 else 1e9
    r=minimize(f,c0,method='Nelder-Mead',options=dict(xatol=1e-9,fatol=1e-14,maxiter=8000,maxfev=8000)); r=minimize(f,r.x,method='Nelder-Mead',options=dict(xatol=1e-10,fatol=1e-15,maxiter=8000,maxfev=8000))
    return sum(a*x for a,x in zip(r.x,X))/np.outer(w,w),r.fun,energy(T0,d,g,v)
if __name__=='__main__':
    N=int(sys.argv[1]);rs=float(sys.argv[2]);dim=int(sys.argv[3]); terms=[(0,0),(0,1),(1,1)]+([(0,2)] if len(sys.argv)>5 else [])
    ch,L=channels(N,dim,int(sys.argv[4])); A=L**dim; rows=[]
    for q,qv,d in ch:
        u,c=np.unique(d,return_counts=True); g=2.0*c; v=(2*np.pi/q if dim==2 else 4*np.pi/q/q)/A*rs
        T=riccati(u,g,v); P,E,E0=best(u,g,v,terms)
        for i in range(len(u)):
            for j in range(i,len(u)): rows.append((q,qv,2*(u[i]+u[j]),u[i],u[j],A*T[i,j],A*P[i,j]))
    rows.sort(key=lambda r:(r[2],r[0]))
    print('N %d rs %g dim %d: area times amplitude of unlike pairs; terms'%(N,rs,dim),terms)
    for r in rows[:24]: print('q %.3f %s D %.3f (%.2f %.2f) ring %.2f smooth part %.2f rest %.2f | trained rule %.2f'%(r[0],r[1],r[2],r[3],r[4],r[5],r[6],r[5]-r[6],-6*np.exp(-0.6*r[2])*(1-1.1*np.exp(-r[0]**2))))
