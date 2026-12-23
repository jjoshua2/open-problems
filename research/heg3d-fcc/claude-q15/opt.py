# python opt.py OUT NU:ND RS INIT ITER WALKERS TAU NL EPS [FREE] [seed] : stochastic reconfiguration; INIT = an optimized file of any size, cell or density; resumable
import numpy as np, heg, export, sys, os, time
out,n,rs,init,it,W,tau,nl,eps=sys.argv[1],tuple(int(v) for v in sys.argv[2].split(':')),float(sys.argv[3]),sys.argv[4],int(sys.argv[5]),int(sys.argv[6]),float(sys.argv[7]),int(sys.argv[8]),float(sys.argv[9])
free=(sys.argv[10] if len(sys.argv)>10 else 'up,ua,pc,ps,T,ep,ea').split(','); seed=int(sys.argv[11]) if len(sys.argv)>11 else 1; AVG=float(os.environ.get('AVG','.5')); LAM=float(os.environ.get('LAM','1e-8'))
g=export.gas(n,rs); nn=n; n=g.n
if os.path.exists(out): z=np.load(out); th,X,k0,fb,Sb,ths,hist=z['th'],z['X'],int(z['k']),z['fb'],z['Sb'],list(z['ths']),list(z['hist'])
else:
    th=heg.transfer(g,init)
    zi=np.load(init); X=g.start(W,seed) if 'nu' not in zi or (int(zi['nu']),int(zi['nd']))!=(g.nu,g.nd) else np.tile(zi['X'],(W//len(zi['X'])+1,1))[:W]*rs/float(zi['rs']); k0=0; fb=0; Sb=0; ths=[]; hist=[]; g.set(th)
    X=heg.warm(g,X,nl,eps,seed)
fr=np.flatnonzero(np.isin(g.lab,free)); t0=ts=time.time(); b1,b2=.8,.9
for k in range(k0,it):
    g.set(th); lp,a=g.hmc(X,2,nl,eps,seed*10**6+k); g.kick(X,seed*10**6+k+5*10**5); m=g.measure(X); E=m['E']; med=np.median(E); mad=np.median(abs(E-med)); kg=m['Kg']; km=np.median(kg); ok=(abs(E-med)<8*mad)&(kg<km+12*np.median(abs(kg-km))); out_=int((~ok).sum())  # samples next to a node would dominate the backflow slope
    if out_: X[~ok]=X[np.random.default_rng(seed*7+k).choice(np.flatnonzero(ok),out_)] if (~ok).sum()<.02*len(X) and k%25==0 else X[~ok]
    Ea=E; E=E[ok]; Ec=E*n/1e6; O=m['O'][ok][:,fr]; O0=O-O.mean(0)
    f=O0.T@(Ec-Ec.mean())/len(E); S=O0.T@O0/len(E)
    if not np.ndim(fb): fb=0*f; Sb=0*S
    j=k+1; fb=b1*fb+(1-b1)*f; Sb=b2*Sb+(1-b2)*S; fh=fb/(1-b1**j); Sh=Sb/(1-b2**j); d=np.sqrt(np.diag(Sh))+1e-12; Q=Sh/d/d[:,None]+max(LAM,1e-4*10**(-k/8))*np.eye(len(d)); step=np.linalg.solve(Q,fh/d)
    nrm=np.sqrt(step@(Sh/d/d[:,None])@step)*tau; lim=min(1,.35/nrm); th=th.copy(); th[fr]-=tau*lim*step/d; hist.append((Ea.mean(),E.std(),a,nrm)); ths.append(th.copy())
    if (k+1)%20==0: h=np.array(hist[-20:]); print(k+1,'E',np.median(h[:,0]).round(1),'+-',(h[:,1].mean()/np.sqrt(20*len(X))).round(1),'sd',h[:,1].mean().round(0),'acc',h[:,2].mean().round(2),'step',h[:,3].mean().round(3),f'{time.time()-t0:.0f}s',flush=True)
    if time.time()-ts>60 or k+1==it:
        ts=time.time(); av=np.mean(ths[int(len(ths)*(1-AVG)):],0); np.savez(out+'.tmp.npz',th=th,X=X,k=k+1,fb=fb,Sb=Sb,ths=np.array(ths),hist=np.array(hist),avg=av,c=g.c0+g.B@av,free=free,n=n,nu=nn[0],nd=nn[1],rs=rs,lc=g.Lc,gl=g.gl); os.replace(out+'.tmp.npz',out)
