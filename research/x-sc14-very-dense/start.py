"""python start.py rs : least-squares smooth start from patunz's published checkpoint"""
import os, sys, numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(HERE, '..', 'dress-3d'))
import fn3, vmc3
rs = sys.argv[1]; g = fn3.Gas(14, float(rs))
P = vmc3.published(g.C, f"/workspace/hubbard/heg/qmbl-heg2d/checkpoints/sc_14_P_7_7_{rs}.npz")
np.savez(os.path.join(HERE, 'ckpt', f'start14_{rs}.npz'), **P); print('start', rs)
