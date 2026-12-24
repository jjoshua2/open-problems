from lsw import *; import lsw
ex=full()
def run2(H,m1,m2,nk=32,it=25):
    k,Vx,Vp=model(H,nk); XA,PA=solve_strip(Vx,Vp); XB,PB=XA,PA; R1,R2=m1.shape[1]-1,m2.shape[1]-1; p=[-1e-3*m1,-1e-3*m2]; [z.requires_grad_(True) for z in p]; sym=lambda M:(M+M.transpose(-1,-2))/2; last=0
    TH=lambda: (realspace(p[0]*m1,R1,0,0,H,k),realspace(p[1]*m2,R2,0,0,H,k))
    for step in range(it):
        opt=torch.optim.LBFGS(p,max_iter=30,line_search_fn='strong_wolfe',tolerance_grad=1e-12,tolerance_change=1e-13)
        def f(): opt.zero_grad(); e=energy(XA,PA,XB,PB,*TH(),H,Vx,Vp); e.backward(); return e
        opt.step(f); v=[z.detach().clone().requires_grad_(True) for z in (XA,PA,XB,PB)]; t=[z.detach() for z in TH()]; e=energy(*v,*t,H,Vx,Vp); g=[sym(z) for z in torch.autograd.grad(e,v)]
        XA,PA=solve_strip(g[0],g[1]); XB,PB=solve_strip(g[2],g[3]); e=float(energy(XA,PA,XB,PB,*t,H,Vx,Vp))
        if step>3 and abs(e-last)<1e-8: break
        last=e
    return e,p,(XA,PA,XB,PB)
if __name__=='__main__':
    H=int(sys.argv[1])
    for (R1,r1),(R2,r2) in eval(sys.argv[2]):
        t=time.time(); m1=mask(H,r1,R1); m2=mask(H,r2,R2) if r2 else 0*mask(H,1,0); e,p,_=run2(H,m1,m2); print('H',H,'inner R %d rows %d outer R %d rows %d'%(R1,r1,R2,r2),'loss per seam %.4f per site %.5f'%((e-ex)*H,e-ex),f'{time.time()-t:.0f}s',flush=True)
