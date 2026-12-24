"""fd.py PR: finite-difference check of the kernel's own Laplacian and timing; saves configurations for the comparison with JAX."""
import sys,time;sys.path.insert(0,'/home/claude/q04/k')
import numpy as np;from par import kernel
for a in sys.argv[1:]:
    info,inst,p,k=kernel(a);n=k.nc//int(inst['model'][3]);dim=k.nc//n;rs=float(inst['params']['rs']);L=k.P.L if hasattr(k.P,'L') else None
    A=__import__('cell').cell(inst);rng=np.random.default_rng(1);m=4;x=rng.random((m,n,dim))@A
    for _ in range(150):
        y=x+rng.normal(size=x.shape)*rs*.12;l0=k.logpsi(x.reshape(m,-1))[1];l1=k.logpsi(y.reshape(m,-1))[1];acc=np.log(rng.random(m))<2*(l1-l0);x[acc]=y[acc]
    x=x.reshape(m,-1);np.save(f'/tmp/x{a}.npy',x);t=time.time();s,la=k.logpsi(x);tl=(time.time()-t)/m;t=time.time();lb,lap,g2=k.lap(x);te=(time.time()-t)/m
    print(a,info['instance'],'log values agree',np.abs(la-lb).max(),f'us/logpsi {tl*1e6:.0f} ms/eloc {te*1e3:.2f} => h/seed {(65536*(n+1)*tl+65536*te)/3600:.2f}',(f'fixed-point iterations {__import__("ctypes").c_double(k.l.iters()).value:.1f}' if 'flow' in k.l._name else ''),flush=True)
    h=2e-3*rs;f=lambda z:k.logpsi(z)[1];L1=np.zeros(1);G=0.;x0=x[:1];l0=f(x0)
    E=np.eye(k.nc)*h;v={s:f(x0+s*E) for s in(-2,-1,1,2)};d2=(-v[2]+16*v[1]-30*l0+16*v[-1]-v[-2])/12/h/h;d1=(-v[2]+8*v[1]-8*v[-1]+v[-2])/12/h
    print('  lap',lap[0],d2.sum(),'grad2',g2[0],(d1**2).sum(),flush=True)
