"""Check signs, pointwise log amplitude, and explicit connected energies for the two-term host."""
from validate import parse,connected
from sampler import load,State
from edges import signed
import importlib.util, time
import numpy as np
import os
def build(path):
    z=importlib.util.spec_from_file_location('candidate_'+path,path+'/host_state.py')
    m=importlib.util.module_from_spec(z);z.loader.exec_module(m)
    return m.build(path+'/state.npz')

if __name__=='__main__':
    z=np.load('runs.npz')
    X=np.concatenate([z[f'32_{seed}_x_X'][::8,:2].reshape(-1,192) for seed in (735,791)])
    d=load(32)
    host,adj=build('32'),build('two-shift')
    # Same connected rows for both hosts, no generator overhead in the timer.
    st=State(d)
    ref=np.stack([st.shift(X,b,True) for b in (0,1)],axis=1)
    l,s,e,_=signed(ref)
    q=adj(parse(X))
    print('max log difference',np.max(abs(l-q.real)),'sign mismatches',np.sum(s!=np.sign(np.cos(q.imag))),flush=True)
    assert np.max(abs(l-q.real))<1.e-7 and np.all(s==np.sign(np.cos(q.imag)))
    cases=[connected(x,d) for x in X]
    blocks=[(parse(y),h) for y,h in cases]
    for k,f in enumerate((host,adj)):
        truth=ref[:,0,2] if k==0 else e
        durations=[]; errors=[]
        for rep in range(3):
            start=time.process_time()
            for i,(y,h) in enumerate(blocks):
                a=f(y)
                observed=h@np.exp(a-a[0])/192
                errors.append(abs(truth[i]-observed))
            durations.append(time.process_time()-start)
        print('one' if k==0 else 'two','threads',os.environ.get('OMP_NUM_THREADS'),'parents',len(X),
              'rows',sum(len(y) for y,h in blocks),'max E error',max(errors),'CPU seconds',durations,flush=True)
        assert max(errors)<1.e-7
