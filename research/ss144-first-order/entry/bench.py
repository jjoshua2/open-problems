import ctypes, time, sys, numpy as np
lib = sys.argv[1]
D = ctypes.CDLL("./"+lib); D.qmbl_init(b"state.bin")
P_ = lambda a: a.ctypes.data_as(ctypes.c_void_p)
N=144
def cpp(A):
    A = np.ascontiguousarray(A, np.int8); re, im = np.empty(len(A)), np.empty(len(A)); D.logpsi(P_(A), len(A), N, P_(re), P_(im)); return re
r = np.random.default_rng(1)
d = np.load("../runs/direct_s301.npz")["xs"].reshape(-1,N).astype(np.int8)
big = np.concatenate([d]*2)[:4096].copy()
t=time.time(); cpp(big); print("load 4096", time.time()-t)
Z=big.copy()
for k in range(len(Z)):
    u=r.choice(np.nonzero(Z[k]>0)[0]); w=r.choice(np.nonzero(Z[k]<0)[0]); Z[k,u]=-1; Z[k,w]=1
t=time.time(); cpp(Z); print("near 4096", time.time()-t)
