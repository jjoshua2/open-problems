import ctypes, numpy as np, time, sys
lib=ctypes.CDLL('/workspace/hub183/j06/research/effort-trial-entries/j1j2-8x8-j06/libstate.so')
lib.qmbl_init.argtypes=[ctypes.c_char_p]
assert lib.qmbl_init(sys.argv[1].encode())==0
z=np.load('/workspace/hub183/j06/research/effort-trial-entries/j1j2-8x8-j06/cfg.npz')
x=np.ascontiguousarray(z['x'][:8], dtype=np.int8)
n=len(x); re=np.zeros(n); im=np.zeros(n)
lib.logpsi(x.ctypes.data_as(ctypes.POINTER(ctypes.c_int8)), n, 64, re.ctypes.data_as(ctypes.POINTER(ctypes.c_double)), im.ctypes.data_as(ctypes.POINTER(ctypes.c_double)))
t=time.time()
for _ in range(3):
    lib.logpsi(x.ctypes.data_as(ctypes.POINTER(ctypes.c_int8)), n, 64, re.ctypes.data_as(ctypes.POINTER(ctypes.c_double)), im.ctypes.data_as(ctypes.POINTER(ctypes.c_double)))
print(sys.argv[1], 'sec/config', (time.time()-t)/(3*n), 'logpsi0', re[0])
