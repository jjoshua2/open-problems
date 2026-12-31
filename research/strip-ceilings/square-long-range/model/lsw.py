"""Harmonic (spin-wave) model of strips joined by commuting pair rotations. Turned frame: H = const + S/2 sum_bonds [(x_i+x_j)^2 + (p_i-p_j)^2 - 2].
State: strips A, B alternate. Layer U1 = exp(-i sum th_ij x_i p_j), layer U2 = exp(-i sum ph_ij p_i x_j), i in A, j in B, both seams, translation invariant in x."""
import torch, math, sys, time
torch.set_default_dtype(torch.float64); torch.set_num_threads(1); S=.5
def model(H,nk):
    k=(torch.arange(nk)+.5)*2*math.pi/nk; c=torch.cos(k)
    ch=torch.diag(torch.ones(H-1),1); ch=ch+ch.T
    Vx=(4*torch.eye(H)+ch)[None]+2*c[:,None,None]*torch.eye(H)      # diag: 4 bonds; ring hop 2 cos k
    Vp=(4*torch.eye(H)-ch)[None]-2*c[:,None,None]*torch.eye(H)
    return k,Vx,Vp
def ho(G,K):
    """lowest Tr X G + Tr P K with P = X^-1/4: X"""
    def sq(M): e,u=torch.linalg.eigh(M); return (u*e.clamp_min(1e-300).sqrt()[...,None,:])@u.transpose(-1,-2),(u/e.clamp_min(1e-300).sqrt()[...,None,:])@u.transpose(-1,-2)
    g,gi=sq(G); m,_=sq(g@K@g); X=.5*gi@m@gi; return (X+X.transpose(-1,-2))/2
def solve_strip(G,K): X=ho(G,K); return X,torch.linalg.inv(X)/4
def full(nk=400):
    k=(torch.arange(nk)+.5)*2*math.pi/nk; g=(torch.cos(k)[:,None]+torch.cos(k)[None])/2; return -2*S*S-2*S+2*S*float(torch.sqrt(1-g*g).mean())
def seam_blocks(H):
    """s=0: top row of A next to bottom row of B; s=1: bottom row of A next to top row of B"""
    e=torch.zeros(2,H,H); e[0,H-1,0]=1; e[1,0,H-1]=1; return e
def energy(XA,PA,XB,PB,th,ph,H,Vx,Vp):
    """th, ph: (2,nk,H,H) indexed [s,k,i in A,j in B]"""
    e=seam_blocks(H); t=lambda m:m.transpose(-1,-2)
    # Each A sees two different B strips and vice versa: with two layers correlations spread to further strips; keep a ring of 4 strips A B A' B' to hold them all
    n=4*H; nk=len(XA); Z=torch.zeros(nk,n,n)
    def blocks(th): 
        T=torch.zeros(nk,2*H,2*H)          # rows: A strips (0,1), cols: B strips; order A0 B0 A1 B1; A0 top - B0 bottom, B0 top - A1 bottom, A1 top - B1 bottom, B1 top - A0 bottom
        T[:,:H,:H]=th[0]; T[:,H:,:H]=th[1]; T[:,H:,H:]=th[0]; T[:,:H,H:]=th[1]; return T
    T,F=blocks(th),blocks(ph); d=lambda X: torch.cat([torch.cat([X,0*X],2),torch.cat([0*X,X],2)],1); I=torch.eye(2*H).expand(nk,-1,-1)
    # U1: xB += T^T xA, pA -= T pB ; then U2 (outer): xA += F xB, pB -= F^T pA evaluated in Heisenberg picture: O -> U1+ U2+ O U2 U1
    # x_A -> x_A + F x_B -> x_A + F (x_B + T^T x_A); x_B -> x_B + T^T x_A; p_B -> p_B - F^T p_A -> p_B - F^T (p_A - T p_B); p_A -> p_A - T p_B
    xAA=I+F@t(T); xAB=F; xBA=t(T); xBB=I; pBB=I+t(F)@T; pBA=-t(F); pAA=I; pAB=-T
    X1,X2,P1,P2=d(XA),d(XB),d(PA),d(PB)
    CxAA=xAA@X1@t(xAA)+xAB@X2@t(xAB); CxBB=xBA@X1@t(xBA)+X2; CxAB=xAA@X1@t(xBA)+xAB@X2
    CpAA=P1+pAB@P2@t(pAB); CpBB=pBB@P2@t(pBB)+pBA@P1@t(pBA); CpAB=P1@t(pBA)+pAB@P2@t(pBB)
    Eb=torch.zeros(2*H,2*H); Eb[:H,:H]=e[0]; Eb[H:,:H]=e[1]; Eb[H:,H:]=e[0]; Eb[:H,H:]=e[1]
    q=((CxAA+CxBB)*d(Vx)).sum((1,2))+((CpAA+CpBB)*d(Vp)).sum((1,2))+2*(CxAB*Eb).sum((1,2))-2*(CpAB*Eb).sum((1,2))
    return -2*S*S-2*S+S/2*q.mean()/(4*H)
def realspace(par,R,rA,rB,H,k):
    """par: (2,R+1,H,H) couplings at distance dx = 0..R along the strip (even in dx); only rows within r of the seam"""
    c=torch.cos(k[:,None]*torch.arange(R+1)[None]); c=c*torch.where(torch.arange(R+1)>0,2.,1.); return torch.einsum('kd,sdij->skij',c,par)
def mask(H,r,R,maxd=None):
    m=torch.zeros(2,R+1,H,H)
    for d in range(R+1):
        for i in range(H):
            for j in range(H):
                a=H-1-i; b=j          # rows from the seam 0
                if a<r and b<r and (maxd is None or d+a+b+1<=maxd): m[0,d,i,j]=1; m[1,d,H-1-i,H-1-j]=1
    return m
def run(H,R,r,layers,nk=48,maxd=None,it=60,log=False):
    k,Vx,Vp=model(H,nk); m=mask(H,r,R,maxd); XA,PA=solve_strip(Vx,Vp); XB,PB=XA,PA; e0=float(energy(XA,PA,XB,PB,torch.zeros(2,nk,H,H),torch.zeros(2,nk,H,H),H,Vx,Vp))
    p=[torch.zeros(2,R+1,H,H,requires_grad=True) for _ in range(layers)]
    if layers>1: 
        with torch.no_grad(): p[0]-=1e-3*m; p[1]-=1e-3*m
    G=[Vx.clone().requires_grad_(True) for _ in range(4)]
    sym=lambda M:(M+M.transpose(-1,-2))/2
    last=0
    for step in range(it):
        opt=torch.optim.LBFGS(p,max_iter=30,line_search_fn='strong_wolfe',tolerance_grad=1e-12,tolerance_change=1e-13)
        def f(): opt.zero_grad(); th=realspace(p[0]*m,R,r,r,H,k); ph=realspace(p[1]*m,R,r,r,H,k) if layers>1 else 0*th; e=energy(XA,PA,XB,PB,th,ph,H,Vx,Vp); e.backward(); return e
        opt.step(f)
        # strips: derivative of the energy with respect to X, P gives their harmonic problem
        with torch.enable_grad():
            v=[z.detach().clone().requires_grad_(True) for z in (XA,PA,XB,PB)]; th=realspace(p[0].detach()*m,R,r,r,H,k); ph=realspace(p[1].detach()*m,R,r,r,H,k) if layers>1 else 0*th; e=energy(*v,th,ph,H,Vx,Vp); g=[sym(z) for z in torch.autograd.grad(e,v)]
        XA,PA=solve_strip(g[0],g[1]); XB,PB=solve_strip(g[2],g[3]); e=float(energy(XA,PA,XB,PB,th,ph,H,Vx,Vp))
        if log: print(step,'%.6f'%e,flush=True)
        if step>3 and abs(e-last)<1e-8: break
        last=e
    return e0,e,p
if __name__=='__main__':
    ex=full(); print('exact %.6f'%ex)
    t=time.time()
    for H in (4,8,12):
        k,Vx,Vp=model(H,48); X,P=solve_strip(Vx,Vp); Z=torch.zeros(2,48,H,H); e0=float(energy(X,P,X,P,Z,Z,H,Vx,Vp)); print('H',H,'separate %.6f loss per seam %.4f'%(e0,(e0-ex)*H),f'{time.time()-t:.0f}s',flush=True)
