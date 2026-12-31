from scan3 import *
torch.set_printoptions(precision=4,linewidth=160,sci_mode=False); H=6
for name,kw in (('strips fixed',dict(it=1,u1=False)),('symmetric strips',dict(u1=True)),('free strips',dict(u1=False))):
    m1,m2=mask(H,2,2),mask(H,1,0); nk=32; k,Vx,Vp=model(H,nk)
    e,p,st=run3(H,m1,m2,**kw); t=p[0][0].flip(1)
    if name=='strips fixed': X,P=solve_strip(Vx,Vp); TH=(realspace(p[0].detach()*m1,2,0,0,H,k),realspace(p[1].detach()*m2,0,0,0,H,k)); e=float(energy(X,P,X,P,*TH,H,Vx,Vp))
    print(name,'loss per seam %.4f'%((e-ex)*H),'th(d,a,b):',{(d,a,b):round(float(t[d,a,b]),4) for d in range(3) for a in range(2) for b in range(2) if abs(float(t[d,a,b]))>1e-3},'outer %.4f'%float(p[1][0,0].flip(0)[0,0]))
