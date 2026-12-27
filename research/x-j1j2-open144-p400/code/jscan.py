import numpy as np, pair, cells, jastrow, jhost, jsamp, sys
z=np.load('/workspace/x_j1j2_open144_p400/runs/fitO_a.npz')
L,M,b,J=cells.cell('sqo-12x12-0.3'); N=144
c=pair.Cell(N,b,J,z['f'])
V,lab=jastrow.pair_classes(12)
print('classes', lab, flush=True)
grid=[]
for a in (-0.04,-0.02,0,0.02,0.04):
  for d in (-0.02,0,0.02,0.04,0.06):
    grid.append(np.array([0.0, a, 0.0, d]))
for v in grid:
    X,S,acc=jsamp.sample_host(z['f'], V, v, chains=12, seed=5, burn=25, count=12, thin=1)
    flat=np.ascontiguousarray(S.reshape(-1,N))
    E,_=jhost.host_eloc(c, flat, V, v)
    Ec=E.reshape(S.shape[0], S.shape[1])/N
    m=Ec.mean(1)
    print(np.round(v,3), 'E/N %.6f(%.6f)'%(m.mean(), m.std(ddof=1)/np.sqrt(len(m))), 'acc %.3f'%acc, flush=True)
