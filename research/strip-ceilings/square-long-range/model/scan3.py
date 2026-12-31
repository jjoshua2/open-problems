"""same as scan2, with the strips kept symmetric under staggered rotations (U(1))"""
from scan2 import *
def symm(gx,gp,H):
    """average of the quadratic form over the staggered quarter turn x_j -> s_j p_j: G(k)_{yy'} and K(k+pi)_{yy'} (-1)^(y+y')"""
    nk=len(gx); s=torch.tensor([(-1.)**y for y in range(H)]); sg=torch.outer(s,s); r=lambda M: torch.roll(M,nk//2,0)*sg
    return (gx+r(gp))/2,(gp+r(gx))/2
def run3(H,m1,m2,nk=32,it=30,u1=True):
    k,Vx,Vp=model(H,nk); XA,PA=solve_strip(Vx,Vp); XB,PB=XA,PA; R1,R2=m1.shape[1]-1,m2.shape[1]-1; p=[-1e-3*m1,-1e-3*m2]; [z.requires_grad_(True) for z in p]; sym=lambda M:(M+M.transpose(-1,-2))/2; last=0
    TH=lambda: (realspace(p[0]*m1,R1,0,0,H,k),realspace(p[1]*m2,R2,0,0,H,k))
    for step in range(it):
        opt=torch.optim.LBFGS(p,max_iter=30,line_search_fn='strong_wolfe',tolerance_grad=1e-12,tolerance_change=1e-13)
        def f(): opt.zero_grad(); e=energy(XA,PA,XB,PB,*TH(),H,Vx,Vp); e.backward(); return e
        opt.step(f); v=[z.detach().clone().requires_grad_(True) for z in (XA,PA,XB,PB)]; t=[z.detach() for z in TH()]; e=energy(*v,*t,H,Vx,Vp); g=[sym(z) for z in torch.autograd.grad(e,v)]
        if u1: g=[*symm(g[0],g[1],H),*symm(g[2],g[3],H)]
        XA,PA=solve_strip(g[0],g[1]); XB,PB=solve_strip(g[2],g[3]); e=float(energy(XA,PA,XB,PB,*t,H,Vx,Vp))
        if step>3 and abs(e-last)<1e-8: break
        last=e
    return e,p,(XA,PA,XB,PB)
if __name__=='__main__':
    H=int(sys.argv[1])
    for (R1,r1),(R2,r2) in eval(sys.argv[2]):
        m1=mask(H,r1,R1); m2=mask(H,r2,R2) if r2 else 0*mask(H,1,0); a=run3(H,m1,m2,u1=False)[0]; b=run3(H,m1,m2)[0]; print('H',H,'inner R %d rows %d outer R %d rows %d'%(R1,r1,R2,r2),'loss per seam: free %.4f, symmetric strips %.4f'%((a-ex)*H,(b-ex)*H),flush=True)
