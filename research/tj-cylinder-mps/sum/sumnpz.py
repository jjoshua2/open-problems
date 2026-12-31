"""sumnpz.py STATE.npz PACKED.msgpack OUT.npz: the C++ state file with the images of the packed one"""
import sys, numpy as np, flax
v = flax.serialization.msgpack_restore(open(sys.argv[2], 'rb').read())['params']; z = np.load(sys.argv[1]); np.savez(sys.argv[3], **{k: z[k] for k in z.files}, perm=v['perm'], chi=v['chi'])
