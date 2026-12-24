import bcc27 as b, numpy as np, itertools
for rs in (30,70):
    C=b.Cell(rs)
    S=b.sites(C)
    print(rs,'unique sites', len(np.unique(np.round(S,6),axis=0)), 'of', len(S))
    # primitive bcc sites of the 3x3x3 supercell: supercell vectors are 3*primitive
    prim=C.A/3
    P=np.array(list(itertools.product(range(3),repeat=3)),float)@prim
    P=b.minimg_np(C,P-P.mean(0))
    d=np.linalg.norm(P[:,None]-P[None],axis=-1); d=d[d>1e-9]
    print(' nn distance between crystal sites', d.min(), 'supercell nn', C.dnn)
