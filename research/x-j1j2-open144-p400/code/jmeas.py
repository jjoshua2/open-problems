import numpy as np, sys, pair, cells, jastrow, jhost, jsamp
v = np.array([float(x) for x in sys.argv[1].split(',')])
seed = int(sys.argv[2])
z=np.load('/workspace/x_j1j2_open144_p400/runs/fitO_a.npz')
L,M,b,J=cells.cell('sqo-12x12-0.3'); N=144
c=pair.Cell(N,b,J,z['f'])
V,lab=jastrow.pair_classes(12)
X,S,acc=jsamp.sample_host(z['f'], V, v, chains=16, seed=seed, burn=40, count=30, thin=2)
flat=np.ascontiguousarray(S.reshape(-1,N))
E,_=jhost.host_eloc(c, flat, V, v)
Ec=E.reshape(S.shape[0], S.shape[1])/N
m=Ec.mean(1)
print('v', v, 'seed', seed, 'E/N %.6f(%.6f)'%(m.mean(), m.std(ddof=1)/np.sqrt(len(m))), 'var', Ec.var(), 'min', Ec.min(), 'max', Ec.max(), 'acc', acc, 'chain', np.round(m,5), flush=True)
np.save(sys.argv[3], Ec)
