"""Cross-check the direct local-energy route against the pinned PR hosts."""
import importlib.util
import numpy as np
from sampler import load, vectors, State, fourier
from edges import signed, hop
from shell import shell,moved

def parse(x):
    return np.concatenate((x>>1,x&1),axis=-1).astype(np.int8)

def connected(x,d):
    # Independent list from unordered bonds, with occupation-order parity.
    Y=[x]
    H=[8.0*np.count_nonzero(x==3)]
    for i in range(len(x)):
        for j in d['nn'][i]:
            if i>=j:continue
            for b in (1,2):
                if (x[i]^x[j])&b:
                    y=x.copy()
                    y[i]^=b
                    y[j]^=b
                    Y.append(y)
                    H.append(-(-1)**int(np.count_nonzero((x[i+1:j]&b))%2))
    return np.asarray(Y),np.asarray(H)

def host_test(ly):
    z=importlib.util.spec_from_file_location(f'state_{ly}',f'{ly}/host_state.py')
    module=importlib.util.module_from_spec(z)
    z.loader.exec_module(module)
    f=module.build(f'{ly}/state.npz')
    d=load(ly); st=State(d)
    L=int(d['L'])
    X=np.load(f'{ly}_701_x.npz')['X']
    X=np.stack((X[0,0],X[15,7],X[23,15],X[-1,-1]))
    O=st.orbit(X)
    a,h,_=vectors(O)
    n,w=fourier(O)
    mult=np.array([1,2,2,2,1])/8
    assert np.max(abs(n[...,1:]@mult-n[...,0]))<1e-12
    assert np.max(abs(w[...,1:]@mult-1))<1e-12
    assert np.max(abs(O[...,0,:]-st.shift(X,8,True)))<1e-8
    assert np.max(abs(O[...,:2]-st.orbit(X,False)[...,:2]))<1e-8
    assert np.max(abs(O[...,:2]-State(moved(d,0.,0.)).orbit(X,False)[...,:2]))<1e-8
    l,s,e,_=signed(O if ly==16 else O[:,:1])
    q=f(parse(X))
    assert np.all(s==np.sign(np.cos(q.imag)))
    assert np.max(abs(l-q.real))<1e-8
    print('cell',ly,'max log difference',np.max(abs(l-q.real)),flush=True)
    for i,x in enumerate(X):
        Y,H=connected(x,d)
        r=hop(x[None],d['nn'],i+800)
        y,m=r[0][0],r[1][0]
        assert m[0]==len(Y)-1
        k=np.flatnonzero((Y==y).all(-1))
        assert len(k)==1 and H[k[0]]==-m[1]
        amp=f(parse(Y))
        E=H@np.exp(amp-amp[0])/L
        print(i,len(H)-1,'direct',E.real,'delta',abs(E-e[i]),flush=True)
        assert abs(E-e[i])<1e-8

if __name__=='__main__':
    for ly in (16,32):
        host_test(ly)
