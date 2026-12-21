import sys,ctypes as ct, numpy as np,json
from pathlib import Path
sys.path.insert(0,'stiffness')
from sweep import base,cache,targets,rh,descr
from draw import weights2
dest=Path('origins/data')
def combo(key):
    A,B=base(74,30),weights2(74,30)['base']
    return np.concatenate([A if k=='A' else B for k in key])
def generate(tag):
    if len(tag)==3 and set(tag)<=set('AB'):
        n=74;r=30;b=combo(tag)
        seed=17000000+100*int(tag.replace('A','0').replace('B','1'),2)
        lib=ct.CDLL('./origins/mix.so')
        lib.sample.argtypes=targets.native.sample.argtypes;lib.sample.restype=None
        h=(16,768)
    else:
        n,r=map(int,tag.split('_'));seed=17400000+n*1000+r
        b=base(n,r);lib=targets.native;h=(16,896)
    y=np.empty((*h,7+2*n));step=.21*(30/r)**.25*(14/n)**.15
    lib.sample(2,n,n//2,r,b.ctypes.data,seed,h[0],2304,h[1],6,step,None,y.ctypes.data,None,None)
    err=0.
    if tag in ('AAA','BBB'):
        x=np.ascontiguousarray(y[:,0,7:]);q=np.empty((len(x),6+2*n))
        targets.native.sample(2,n,n//2,r,b.ctypes.data,0,len(x),0,0,0,0.,x.ctypes.data,q.ctypes.data,None,None)
        err=np.max(abs(q[:,:6]-y[:,0,:6]));assert err<1.e-6,err
    v=dict(seed=seed,h=h,energy=descr(y[:,:,5]),logrh=rh(y[:,:,0]),accept=y[:,-1,6].mean(),err=err)
    np.save(cache/('mix'+tag),y)
    (dest/('mix'+tag+'.json')).write_text(json.dumps(v,indent=1))
    print(tag,v,flush=True)
if __name__=='__main__':
    for tag in sys.argv[1:]:generate(tag)
