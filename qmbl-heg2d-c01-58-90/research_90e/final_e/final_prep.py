import numpy as np
S = np.load('/workspace/c01_58_90/snap_c01_135/samples.npz')
nb = S['X'].shape[0]; print('blocks', nb, S['X'].shape)
lo = 120  # 1-based first block
Xs = S['X'][lo-1:nb]; lps = S['lp_s'][lo-1:nb]; lpb = S['lp_b'][lo-1:nb]
np.savez('/workspace/c01_58_90/final_e/plateau_%d_%d.npz' % (lo, nb), X=Xs, lp_s=lps, lp_b=lpb, block0=lo)
print('saved', Xs.shape)
