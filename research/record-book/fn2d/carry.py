"""Carry the pair, three-electron and backflow functions of a trained 26-electron state to another closed-shell size at the same density.
Backflow (which sets the zeros): the same function of distance. Pair function: the 26-electron one plus the difference of the RPA pair functions of the two cells.
The three amplitudes that mix empty shells into the 26-electron determinant have no counterpart at other sizes and are dropped."""
import numpy as np, os
P=os.environ['PARENT26']
def cellk(N,kmax):
    L=np.sqrt(np.pi*N); k=2*np.pi/L; m=int(kmax/k)+1; g=np.arange(-m,m+1); a,b=np.meshgrid(g,g,indexing='ij'); m2=(a**2+b**2).ravel(); keep=(m2>0)&(m2<=(kmax/k)**2); return L,k,a.ravel()[keep],b.ravel()[keep],m2[keep]
def rpa_pair(N,rs,pts,kmax=14.):
    """U(r)=sum_k u_k cos(k.r) with log psi = sum_{i<j} U(r_ij); Gaskell form in units of rs, Fermi gas S0"""
    L,k,a,b,m2=cellk(N,kmax); q=k*np.sqrt(m2); kF=np.sqrt(2.); y=np.minimum(q/(2*kF),1.); S0=2/np.pi*(np.arcsin(y)+y*np.sqrt(1-y*y)); n=1/np.pi
    v=2*np.pi/q*rs                       # Coulomb in units where kinetic = q^2/2 (lengths in rs, energies times rs^2)
    u=(-1/S0+np.sqrt(1/S0**2+4*n*v/q**2))/2/n          # psi=exp(-1/2 sum_{i!=j} u)
    w=np.exp(-(q/kmax*1.2)**4)            # soft end of the sum
    out=np.zeros(len(pts))
    for i in range(0,len(q),400): out-=(u[i:i+400]*w[i:i+400]/(L*L)*np.cos(k*(np.outer(pts[:,0],a[i:i+400])+np.outer(pts[:,1],b[i:i+400])))).sum(1)
    return out
SHELL=(1,2,4,5)
def waves(N,pts):
    L=np.sqrt(np.pi*N); k=2*np.pi/L; o=[]
    for m in SHELL: o.append(sum(2*np.cos(k*(a*pts[:,0]+b*pts[:,1])) for a in range(0,3) for b in range(-2,3) if a*a+b*b==m and (a>0 or b>0)))
    return np.array(o).T              # |rho_k|^2-N summed over half the shell = sum_{i<j} 2 cos
def poly_eval(base,rs,s,e,r,rc):
    f=np.zeros(9)
    for j in range(8): f[j+(1 if (not e and j>0) else 0)]=base[(e*2+s)*8+j]*rs**(j+(1 if (not e and j>0) else 0)+3)
    if not e: f[1]=(3*rc**2*f[0]-rs/(3. if s==0 else 1.))/rc**3
    return np.where(r<rc,(r-rc)**3*np.polyval(f[::-1],r),0.)
def fit_poly(rs,s,e,r,val,rc,w):
    """coefficients in the engine's convention"""
    A=[]; y=val.copy(); q=np.where(r<rc,(r-rc)**3,0.)
    for j in range(8):
        l=j+(1 if (not e and j>0) else 0); c=q*r**l
        if not e and j==0: c=q*(1+3*r/rc)          # the linear term follows from the contact condition
        A.append(c)
    if not e: y=y+q*r*rs/(3. if s==0 else 1.)/rc**3
    A=np.array(A).T; sc=np.abs(A).max(0); c=np.linalg.lstsq(A/sc*w[:,None],y*w,rcond=1e-10)[0]/sc
    return np.array([c[j]/rs**(j+(1 if (not e and j>0) else 0)+3) for j in range(8)]),np.sqrt((((A@c-y)*w)**2).sum()/(w**2).sum())
def carry(name,rs,N,N0=26):
    z=np.load(P+'/'+name); b0,f0,n0=z['base'],z['field'],z['node']; L0=np.sqrt(np.pi*N0); rc0=L0/2; L=np.sqrt(np.pi*N); rc=L/2; rng=np.random.default_rng(3)
    base=np.zeros(36); pts=(rng.random((6000,2))-.5)*L; r=np.hypot(*pts.T); w=np.ones(len(r))
    # target pair functions
    small=(rng.random((1,2))*0+pts); rin=np.minimum(r,rc0*.999); dirn=pts/r[:,None]
    in0=dirn*rin[:,None]
    Uwave0=waves(N0,in0)@b0[32:36]; R0=rpa_pair(N0,rs,in0); R=rpa_pair(N,rs,pts); err=[]
    fade=np.where(r<rc0*.999,1.,np.exp(-((r-rc0)/1.)**2)); W=waves(N,pts)
    # joint fit of both channels: polynomials per channel, shared waves
    A=[];y=[]; rows=[]
    tgt=[]
    for s in (0,1):
        U0=poly_eval(b0,rs,s,0,rin,rc0)+Uwave0; d=U0-R0; tgt.append(R+fade*(d-d[r>rc0*.9].mean())+0*r)
    q=np.where(r<rc,(r-rc)**3,0.); M=[]
    def block(s):
        c=[]
        for j in range(8):
            l=j+(1 if j>0 else 0); c.append(q*(1+3*r/rc) if j==0 else q*r**l)
        return np.array(c).T
    B=block(0); sc=np.abs(B).max(0); Z=np.zeros_like(B); one=np.ones((len(r),1)); zero=np.zeros((len(r),1))
    A=np.block([[B/sc,Z,W,one,zero],[Z,B/sc,W,zero,one]]); y=np.concatenate([tgt[s]+q*r*rs/(3. if s==0 else 1.)/rc**3 for s in (0,1)])
    c=np.linalg.lstsq(A,y,rcond=1e-11)[0]; err.append(np.std(A@c-y))
    for s in (0,1):
        for j in range(8): base[s*8+j]=c[s*8+j]/sc[j]/rs**(j+(1 if j>0 else 0)+3)
    base[32:36]=c[16:20]
    for s in (0,1):
        v=poly_eval(b0,rs,s,1,r,rc0); g=np.linspace(.02,rc,1500); vg=poly_eval(b0,rs,s,1,g,rc0); cc,e=fit_poly(rs,s,1,g,vg,rc,g); base[16+s*8:24+s*8]=cc; err.append((e,np.sqrt((vg**2*g**2).sum()/(g**2).sum())))
    field=f0.copy(); field[32:40]*=N0/N; node=n0.copy(); node[14:17]=0.
    return base,field,node,err
if __name__=='__main__':
    for N in (42,58):
        b,f,n,e=carry('nodes/params-26_10.npz',10.,N); print(N,'fit errors',e); print(' waves',b[32:36]); print(' node',np.round(n,4))
