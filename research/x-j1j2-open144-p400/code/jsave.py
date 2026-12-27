import numpy as np, sys, jastrow, jsamp
v = np.array([float(x) for x in sys.argv[1].split(',')])
seed = int(sys.argv[2]); out = sys.argv[3]
z=np.load('/workspace/x_j1j2_open144_p400/runs/fitO_a.npz')
V,lab=jastrow.pair_classes(12)
X,S,acc=jsamp.sample_host(z['f'], V, v, chains=8, seed=seed, burn=80, count=8, thin=3)
np.savez(out, X=S.reshape(-1, S.shape[-1]), v=v, acc=acc)
print('saved', out, S.shape, 'acc', acc, flush=True)
