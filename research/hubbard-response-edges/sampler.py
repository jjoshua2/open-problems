"""Energy screens for two specific frozen checkpoints. Run in this directory."""
import ctypes as ct
import sys, time
from pathlib import Path
import numpy as np
sys.path.insert(0, '16')
from host_state import Par, INTS, REALS
lib = ct.CDLL('./orbit.so')
lib.frun.restype = lib.values.restype = lib.amplitudes.restype = None
def ptr(a):
    assert a.flags.c_contiguous
    return ct.c_void_p(a.ctypes.data)

def load(ly):
    with np.load(f'{ly}/state.npz') as z:
        return {k:z[k] for k in z}

class State:
    def __init__(self, d):
        self.d = d
        self.L, self.N = int(d['L']), int(d['N'])
        assert (self.L,self.N) in ((96,84),(192,168))
        p = self.p = Par()
        p.L, p.N, p.K, p.KB = self.L,self.N,d['nb'].shape[1],d['nbB'].shape[1]
        p.nf, p.nsh, p.U, p.ns, p.ncl = 1,int(d['nsh']),float(d['U']),d['nbS'].shape[1],int(d['ncl'])
        self.keep = []
        for k in INTS + ('nbS','shS','ycl') + REALS:
            a = np.ascontiguousarray(d[k], np.float64 if k in REALS else np.int32)
            self.keep.append(a)
            setattr(p,k,ptr(a))
        p.shell,p.gf,p.bPf = p.shS,p.g,p.bPhi
        self.coef = np.ascontiguousarray(d['coef'],np.float64)
        self.args = (ct.byref(p),ptr(self.coef),ct.c_double(float(d['c0'])))
    def sample(self, chains, seed, ns, burn=70, thin=3):
        r = np.random.default_rng(seed)
        nc = chains
        X = np.zeros((nc,self.L),np.int8)
        for row in X:
            for spin in [1,2]:
                row[r.choice(self.L,self.N//2,replace=False)] += spin
        rng = r.bit_generator.random_raw((nc,4))
        out = np.empty((ns,nc,self.L),np.int8)
        ll = np.empty((ns,nc))
        info = np.zeros(2)
        lib.frun(*self.args,nc,ptr(X),ptr(rng),burn,ns,thin,ct.c_double(0.3),80,ptr(out),None,ptr(ll),ptr(info))
        assert np.isfinite(ll).all() and 0 < info[0] < 1
        return out,ll,info
    def val(self,x,energy=True):
        x = np.ascontiguousarray(x,np.int8)
        assert x.shape[-1] == self.L
        for spin in [1,2]:
            assert np.all(np.count_nonzero(x&spin,axis=-1)==self.N//2)
        o = np.empty((*x.shape[:-1],3))
        if energy: lib.values(*self.args,o.size//3,ptr(x),ptr(o),1)
        else: lib.amplitudes(*self.args,o.size//3,ptr(x),ptr(o))
        if not np.isfinite(o).all():
            raise ArithmeticError('singular configuration requires direct fallback')
        return o
    def orbit(self,x,energy=True,batch=8):
        out = []
        for i in range(0,len(x),batch):
            y = x[i:i+batch]
            a = np.stack([self.shift(y,b,energy) for b in range(8)],axis=-2)
            out.append(a)
        return np.concatenate(out)
    def shift(self,x,b,energy):
        q = x.reshape(*x.shape[:-1],6,-1)
        v = self.val(np.roll(q,b,-1).reshape(x.shape),energy)
        swaps = 0
        for t in [1,2]:
            front = np.count_nonzero(q[...,-b:]&t,axis=-1)
            back = np.count_nonzero(q[...,:-b]&t,axis=-1)
            swaps += (front*back).sum(-1)
        v[...,1] *= 1-2*(swaps%2)
        return v

def vectors(o, norm=None):
    ll,sg,e = np.moveaxis(o,-1,0)
    if norm is None: norm = np.logaddexp.reduce(2*ll,axis=-1,keepdims=True)/2
    a = sg*np.exp(ll-norm)
    return a,a*e,norm

def fourier(o):
    a,h,_ = vectors(o)
    v = np.fft.rfft(a,axis=-1)
    u = np.fft.rfft(h,axis=-1)
    n = (v.conjugate()*u).real
    w = abs(v)**2
    return np.concatenate([(a*h).sum(-1,keepdims=True),n],-1), np.concatenate([np.ones_like(w[...,:1]),w],-1)

def jk(n,w):
    # shape (draw, chain, estimate). Keep complete independently started chains.
    a,b = n.sum(0),w.sum(0)
    E = a.sum(0)/b.sum(0)
    leaves = (a.sum(0)-a)/(b.sum(0)-b)
    return E,(leaves-leaves.mean(0))*np.sqrt((len(a)-1)/len(a))

def stats(o):
    n,w = fourier(o)
    E,z = jk(n,w)
    print('E',np.round(E,7),'se',np.round(np.linalg.norm(z,axis=0),7))
    print('delta(1e-6)', ((E[1]-E[0])*1e6).round(2), '+-', (np.linalg.norm(z[:,1]-z[:,0])*1e6).round(2),
          'overlaps',np.round(w.mean((0,1)),4),flush=True)

if __name__ == '__main__':
    ly,seed,nc,ns,burn,thin = map(int,sys.argv[1:])
    t = time.time()
    st = State(load(ly))
    name = f'{ly}_{seed}'
    X,ll,info = st.sample(nc,seed,ns,burn,thin)
    print(name,'sample',time.time()-t,info,flush=True)
    np.savez(name+'_x',X=X,ll=ll,info=info)
    for b in (0,8):
        p = st.shift(X[0],b,False)
        print('period',b,abs(p[:,0]-ll[0]).max(),np.count_nonzero(p[:,1]!=st.val(X[0],False)[:,1]),flush=True)
    out = []
    for i in range(0,ns,8):
        o = st.orbit(X[i:i+8])
        out.append(o)
        full = np.concatenate(out)
        print(name,len(full),time.time()-t,'max log drift',abs(full[...,0,0]-ll[:len(full)]).max(),flush=True)
        stats(full)
        np.savez(name,o=full)
