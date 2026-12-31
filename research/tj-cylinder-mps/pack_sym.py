"""Add a symmetry sum to a state of pack_any.py. usage: pack_sym.py IN.msgpack OUT.msgpack L W NAMES CHI   (NAMES of 1,mx,my,r2,d,r,r',d')"""
import sys, numpy as np, flax
v = flax.serialization.msgpack_restore(open(sys.argv[1], 'rb').read()); L, W = int(sys.argv[3]), int(sys.argv[4]); s = np.arange(L*W).reshape(W, L)
T = {'1': s, 'mx': s[::-1], 'my': s[:, ::-1], 'r2': s[::-1, ::-1]}
if L == W: T.update({'d': s.T, 'r': s.T[::-1], "r'": s.T[:, ::-1], "d'": s.T[::-1, ::-1]})
v['params']['perm'] = np.array([T[k].ravel() for k in sys.argv[5].split(',')], np.int32); v['params']['chi'] = np.array([float(c) for c in sys.argv[6].split(',')])
open(sys.argv[2], 'wb').write(flax.serialization.msgpack_serialize(v))
