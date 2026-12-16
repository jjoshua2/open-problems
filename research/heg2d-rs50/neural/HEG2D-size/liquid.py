# SPDX-License-Identifier: Apache-2.0
"""Finite periodic HNC for a pair-only charge proxy. No position samples."""
from mode_bank import *
from state_capped import _g_shells,_closed_shell

def solve(k,p,M=96,extra=True,pauli=True):
    n,r,up,L=box(k)
    R=np.linalg.norm(np.fft.fftfreq(M)[np.indices((M,M))],axis=0)
    axis=np.fft.fftfreq(M)*M
    q=2*np.pi*np.hypot(axis[:,None],axis[None,:])*r/L
    def fft(a):return np.fft.fft2(a).real*(n/M**2)
    def inv(a):return np.fft.ifft2(a).real*(M**2/n)
    # Ideal spin-averaged exchange hole and HNC inverse.
    h0=np.zeros_like(q)
    for count in [up,n-up]:
        if count:
            m=_closed_shell(count,2*np.pi)
            occ=np.zeros_like(q)
            occ[tuple(np.vstack([m,-m,[[0,0]]]).astype(int).T)]=1
            h0-=inv(occ)**2
    s0=1+fft(h0)
    s0[0,0]=1
    C0=1-1/s0
    H=p['cutoff']
    d=np.minimum(R*L,H)
    def u(tag,g):
        v=p['u_'+tag]
        return (d-H)**3*np.polynomial.polynomial.polyval(d,np.insert(v,1,(3*H*H*v[0]-g)/H**3))
    U=u('par',1/3)
    if up<n:U=(U+u('anti',1))/2
    A=fft(U)
    for grid,w in zip(_g_shells(2*np.pi,len(p['p'])),p['p']):A[tuple(grid.astype(int).T)]+=n*w
    if extra:
        t=tau50*(r/50)**1.5
        a=2*np.sqrt(t)*q/r
        A-=2*(1+r/20)*t/(r*np.maximum(q,1.e-6))*erfc(a)
    A[0,0]=0
    V=2*A
    if pauli:V+=C0+fft(np.log(np.maximum(1+h0,1.e-10))-h0)
    V[0,0]=0
    # c=V+c_short, exponent=g-1-c_short. Iterate indirect short correlations.
    b=np.zeros_like(R)
    for i in range(3000):
        short=np.expm1(b)-b
        C=V+fft(short)
        C[0,0]=0
        S=1/(1-C)
        S[0,0]=0
        assert S.min()>=0 and np.isfinite(S).all(),(i,S.min())
        db=inv(S-1)-short-b
        if abs(db).max()<1.e-9:break
        b+=.35*db
    return S,np.exp(b),i,abs(db).max()
def model(name):
    inst,p,_=(crossed.load if name in crossed.cases else check_action.load)(name)
    k=cases[name][1]
    if basepoint(name)[2]:p['p']=p['p']+norm_change(name)
    return k,p
def predict(name,M=96,extra=True,pauli=True):
    k,p=model(name)
    n,r,_,L=box(k)
    S,g,i,err=solve(k,p,M,extra,pauli)
    b=norm_change(name)*(-1 if name=='blind' else 1)
    t=tau50*(r/50)**1.5
    mult=1+r/20
    z=2*np.pi*r/L
    sets=_g_shells(2*np.pi,8)
    grid=np.vstack(sets).astype(int)
    u=np.repeat(n*b,[len(j) for j in sets])
    h=np.array([(a,b) for a in range(-M//2,M//2) for b in range(-M//2,M//2) if a or b])
    q=z*np.linalg.norm(h,axis=1)
    a=2*np.sqrt(t)*q/r
    W=-2*mult*t/(r*q)*(erfc(a*np.sqrt(mult))-erfc(a))
    H=-2*mult*t/(r*q)*erfc(a)*np.exp(-q*q/4)
    G=(grid@h.T)*(z/r)**2
    def look(v):return S[tuple(np.moveaxis(v,-1,0))]
    cov=look(grid)[:,None]*look(h)[None]*look(grid[:,None]-h[None])/n
    diag=(grid[:,None]==h).all(-1)*look(grid)[:,None]
    proj=lambda v:-1e6/n*(u@(G*v))@np.column_stack([W,H/3])
    return dict(diagonal=proj(diag),convolution=proj(diag+cov),iterations=i,error=err,shells=look(grid)[np.r_[0,np.cumsum([len(v) for v in sets[:-1]])]])
if __name__=='__main__':
    for name in sys.argv[1:]:
        print(name,predict(name),flush=True)

def conditional(k,p,b,M=96):
    n,r,_,L=box(k)
    S,g,i,err=solve(k,p,M)
    t=tau50*(r/50)**1.5
    mult=1+r/20
    def fft(x):return np.fft.fft2(x)*(n/M**2)
    def inv(x):return np.fft.ifft2(x)*(M**2/n)
    B=np.zeros_like(S)
    for grid,a in zip(_g_shells(2*np.pi,8),b):B[tuple(grid.astype(int).T)]=n*a
    u=np.fft.fftfreq(M)*M*2*np.pi*r/L
    q=np.maximum(np.hypot(u[:,None],u[None,:]),1.e-16)
    a=2*np.sqrt(t)*q/r
    W=-2*mult*t/(r*q)*(erfc(a*np.sqrt(mult))-erfc(a))
    H=-2*mult*t/(r*q)*erfc(a)*np.exp(-q*q/4)
    def grad(f):return inv(1j*u[:,None]*f).real
    def cross(h):
        F=grad(B)
        J=grad(h)
        s=-2*1e6/r**2*n/M**2
        return s*np.array([np.sum(g*F*J),np.sum(g*J*(F+inv(fft(g*F)*(S-1)).real)),np.sum(g*J*(F+inv(fft(F)*(S-1)).real))])
    return cross(W),cross(H/3)
