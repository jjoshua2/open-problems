import ctypes, sys, time, subprocess, numpy as np
h, lib, ext = sys.argv[1:]; l = ctypes.CDLL('st/' + lib); assert l.qmbl_init(f'st/{h}.{ext}'.encode()) == 0
z = np.load(f'../fscore/square_256_P_3.05_cfg.npz'); f = lambda x: (lambda r, i: (l.logpsi(x.ctypes.data_as(ctypes.c_void_p), len(x), 256, r.ctypes.data_as(ctypes.c_void_p), i.ctypes.data_as(ctypes.c_void_p)), r)[1])(np.zeros(len(x)), np.zeros(len(x)))
x = np.ascontiguousarray(z['x'], np.int8); d = abs(f(x) - z['logpsi']).max(); y = np.ascontiguousarray(np.tile(x, (512, 1))); f(y); t = time.time(); f(y); print(h, lib, 'largest difference %.1e, %.2f us a configuration on 4 cores' % (d, (time.time() - t) / len(y) * 1e6))
