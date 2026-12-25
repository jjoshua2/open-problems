"""Ring theory: amplitude of single pair lifts (k,l)->(k+q,l-q) of unlike spins, no fitted number.
Compare with the 2D thread's trained rule a*A = -6 exp(-0.6 D)(1-1.1 exp(-q^2)), D=K^2+L^2-k^2-l^2, units of rs."""
import numpy as np, itertools, sys
def channels(N,dim,q2max):
    n1=N//2; r=range(-6,7); ks=sorted(itertools.product(r,repeat=dim),key=lambda k:sum(a*a for a in k))[:n1]
    occ=set(ks); L=(4*np.pi/3*N)**(1/3) if dim==3 else np.sqrt(np.pi*N); b=2*np.pi/L; kk=np.array(ks); out=[]
    for q in itertools.product(range(0,6),repeat=dim):
        q2=sum(a*a for a in q)
        if not(0<q2<=q2max and list(q)==sorted(q)): continue
        al=np.array([tuple(a) not in occ for a in kk+np.array(q)]); d=b*b*(q2/2+kk[al]@np.array(q)); out.append((b*np.sqrt(q2),q,np.round(d,9)))
    return out,L
def riccati(d,g,v):
    """T with dT+Td+v(s+Ts)(s+Ts)^T=0; g: how many equal pairs (both spins) each level has. T for single pairs."""
    n=len(d); w=np.sqrt(g); E=np.diag(d*d)+2*v*np.outer(w*np.sqrt(d),w*np.sqrt(d)); ev,U=np.linalg.eigh(E); Om=(U*np.sqrt(ev))@U.T
    # ground state of H=sum d b+b + v (sum w(b+b+))^2/2: M=d^-1/2 Om d^-1/2 -> T=(1-M)/(1+M)
    r=1/np.sqrt(d); M=Om*np.outer(r,r); M=np.outer(np.sqrt(d),np.sqrt(d))*0+M
    T=np.linalg.solve(np.eye(n)+M,np.eye(n)-M); return T/np.outer(w,w)
if __name__=='__main__':
    N=int(sys.argv[1]);rs=float(sys.argv[2]);dim=int(sys.argv[3]);
    ch,L=channels(N,dim,int(sys.argv[4]) if len(sys.argv)>4 else 8); A=L**dim; rows=[]
    for q,qv,d in ch:
        u,c=np.unique(d,return_counts=True); v=(2*np.pi/q if dim==2 else 4*np.pi/q/q)/A*rs   # energies in 1/rs^2
        T=riccati(u,2.0*c,v)
        for i in range(len(u)):
            for j in range(i,len(u)): rows.append((q,qv,2*(u[i]+u[j]),u[i],u[j],A*T[i,j]))
    rows.sort(key=lambda r:(r[2],r[0]))
    for r in rows[:26]: print('q %.3f %s D %.3f d %.3f %.3f  A*T %.2f   trained rule %.2f'%(r[0],r[1],r[2],r[3],r[4],r[5],-6*np.exp(-0.6*r[2])*(1-1.1*np.exp(-r[0]**2))))
