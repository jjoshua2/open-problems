"""Test production-style hosts against fresh signs, individual energies and explicit hops."""
import numpy as np
import os,time
from check_two import build,parse,connected
from sampler import load,State
from analyze import vectors
from windows import source

def exercise(ly,folder,idx,t):
    os.environ['QMBL_BUILD_DIR']=os.path.abspath('grouped-two')
    z=np.load('runs.npz')
    raw=np.concatenate([z[f'{ly}_{s}_x_X'][::8,0] for s in (735,791)])
    o=np.concatenate([source(ly,s)[::8,0] for s in (735,791)])[:,idx]
    a,n=vectors(o)
    logs=n[:,0]+np.log(abs(a@t))
    signs=np.sign(a@t)
    E=((a*o[...,2])@t)/(a@t)
    h=build(folder)
    v=h(parse(raw))
    assert abs(logs-v.real).max()<1.e-8 and np.all(signs==np.sign(np.cos(v.imag)))
    d=load(ly)
    blocks=[connected(x,d) for x in raw]
    y=parse(np.concatenate([p for p,m in blocks]))
    start=time.process_time()
    a=h(y)
    sec=time.process_time()-start
    errors=[]
    at=0
    for j,(p,m) in enumerate(blocks):
        errors.append(abs(m@np.exp(a[at:at+len(p)]-a[at])/(6*ly)-E[j]))
        at+=len(p)
    assert max(errors)<1.e-8
    print(folder,'max log error',abs(logs-v.real).max(),'signs match, max energy error',
          max(errors),'on',len(raw),'parents,',len(y),'connected rows, CPU s',sec,flush=True)
    # Compare to fresh determinant amplitudes on a separate slice of the hop lists.
    r=np.concatenate([p[1:25] for p,m in blocks])
    st=State(d)
    ref=np.stack([st.shift(r,b,False) for b in idx],axis=1)
    a,n=vectors(ref)
    l=n[:,0]+np.log(abs(a@t))
    b=l+1j*np.where(a@t<0,np.pi,0.)
    test=h(parse(r))
    print(folder,'fresh',len(r),'max error',abs(test-b).max(),flush=True)
    assert abs(test-b).max()<1.e-7
    np.savez(folder+'_ref.npz',x=parse(r),logpsi=b)
if __name__=='__main__':
    exercise(32,'three32',[0,1,2],[1,2**.5,1])
    exercise(16,'even16',[0,2,4,6],[1]*4)
