import ctypes, time, sys, numpy as np
N=144
def mk(lib):
    D = ctypes.CDLL("./"+lib); D.qmbl_init(b"state.bin")
    P_ = lambda a: a.ctypes.data_as(ctypes.c_void_p)
    def cpp(A):
        A = np.ascontiguousarray(A, np.int8); re, im = np.empty(len(A)), np.empty(len(A)); D.logpsi(P_(A), len(A), N, P_(re), P_(im)); return re, im
    return cpp
r = np.random.default_rng(1)
d = np.load("../runs/direct_s301.npz")["xs"].reshape(-1,N).astype(np.int8)
Y = np.concatenate([d]*2)[:4096].copy()
seq=[Y.copy()]
for s in range(40):
    for k in range(len(Y)):
        u=r.choice(np.nonzero(Y[k]>0)[0]); w=r.choice(np.nonzero(Y[k]<0)[0]); Y[k,u]=-1; Y[k,w]=1
    seq.append(Y.copy())
ref=None
for lib in sys.argv[1:]:
    c=mk(lib); c(seq[0]); t=time.time(); out=[c(s) for s in seq[1:]]; dt=time.time()-t
    if ref is None: ref=out
    err=max(np.abs(a[0]-b[0]).max() for a,b in zip(out,ref)); sg=sum(int((a[1]!=b[1]).sum()) for a,b in zip(out,ref))
    print(lib, f"{dt/40*1000:.1f} ms/call", err, sg, flush=True)
