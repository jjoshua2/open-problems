"""capcheck.py PR: the compiled code of pull request 14 against our earlier kernel: values, kinetic energy, whole chains in both samplers, speed"""
import sys,os,time;sys.path.insert(0,'/home/claude/q04/k');sys.path.insert(0,'/home/claude/vf');os.chdir('/home/claude/q04')
import numpy as np;from par import kernel;from cell import cell
a=sys.argv[1];os.environ['NOCAP3']='1';info,inst,p,K=kernel(a);del os.environ['NOCAP3'];C=kernel(a)[3];A=cell(inst);n=K.nc//3;r=np.random.default_rng(5)
x=(r.random((16,n,3))@A).reshape(16,-1);s0,l0=K.logpsi(x);s1,l1=C.logpsi(x);print(a,'uniform dlog',abs(l0-l1).max(),'sign',(s0==s1).all())
def draws(k,one):
    d=r.normal(size=(k,16,n,3))
    if one: e=r.integers(0,n,(k,16));d*=(np.arange(n)==e[...,None])[...,None]
    return d.reshape(k,16,-1),np.log(r.random((k,16)))
la=l0
for one,k,st in ((0,300,.03),(1,2000,1.),(0,100,.05)):
    d,u=draws(k,one);t=time.time();X,L,ac=K.run(x,la,st,d,u,A);t0=time.time()-t;t=time.time();Y,M,bc=C.run(x,la,st,d,u,A);t1=time.time()-t
    print('one' if one else 'all','dx',abs(X-Y).max(),'dlog',abs(L-M).max(),'acc',ac.mean(),bc.mean(),f'ms/move {t0/k/16*1e3:.3f} {t1/k/16*1e3:.3f}');x,la=X,L
t=time.time();o=K.lap(x);t0=time.time()-t;t=time.time();q=C.lap(x);t1=time.time()-t;print('lap',[abs(u-v).max() for u,v in zip(o,q)],'T',(-.5*(o[1]+o[2]))[:3],f'ms {t0/16*1e3:.1f} {t1/16*1e3:.1f}')
