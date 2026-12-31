"""64 chains of the summed state through the package: time per step, and the running value against a fresh evaluation"""
import sys, time, importlib.util, numpy as np; sys.path.insert(0,'/home/claude/rs')
def host(name):
    sp=importlib.util.spec_from_file_location(name,'/home/claude/rs/pkg/3p/host_state.py'); m=importlib.util.module_from_spec(sp); sp.loader.exec_module(m); return m.build('/home/claude/rs/pkg/3p/state.npz')
f,g=host('a'),host('b'); L=384; lx,ly=8,48; X=np.load('/home/claude/rs/r/tp176.npz')['x'][:64].copy(); s=np.arange(L); xs,ys=s//ly,s%ly
i=np.flatnonzero((xs+ys)%2==0); np.random.default_rng(1).shuffle(i); X[0]=0; X[0][i[:176]]=3; X[1]=0; X[1][np.sort(i)[:176]]=3   # all pairs on one sublattice, two ways
b=lambda X: np.concatenate([X&1,X>>1],1).astype(np.int8); rng=np.random.default_rng(3); l=f(b(X)); print('start',l[:3].real); n=int(sys.argv[1]); t=time.time(); acc=0
for k in range(n):
    Y=X.copy()
    for q in range(64):
        while 1:
            a=rng.integers(L); d=[((xs[a]+1)%lx)*ly+ys[a],((xs[a]-1)%lx)*ly+ys[a],xs[a]*ly+(ys[a]+1)%ly,xs[a]*ly+(ys[a]-1)%ly][rng.integers(4)]; t_=1+rng.integers(2)
            if X[q,a]&t_ and not X[q,d]&t_: Y[q,a]^=t_; Y[q,d]^=t_; break
    m=f(b(Y)); ok=np.log(rng.random(64))<2*(m.real-l.real); ok&=np.isfinite(m.real); X[ok]=Y[ok]; l=np.where(ok,m,l); acc+=ok.mean()
print(f'{(time.time()-t)/n*1e3:.1f} ms a step of 64, acceptance {acc/n:.2f}'); z=g(b(X)); h=f(b(X)); e_=np.abs(l.real-z.real); print('typical rows',e_[2:].max(),'zero starts',e_[:2]); print('running vs fresh',np.abs(l.real-z.real).max(),np.abs(np.exp(1j*l.imag)-np.exp(1j*z.imag)).max(),'sublattice rows',l[:2].real,z[:2].real)
