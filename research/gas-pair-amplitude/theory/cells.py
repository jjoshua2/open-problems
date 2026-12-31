"""Ring model for finite closed-shell cells, 2D and 3D: what each ingredient leaves missing."""
from ring import *
for dim,N,z in ((3,14,0),(3,38,0),(3,54,0),(3,66,0),(3,114,0),(3,7,1),(3,19,1),(2,10,0),(2,18,0),(2,26,0),(2,42,0),(2,58,0),(2,21,1),(2,37,1)):
    for rs in ((1,5,20) if dim==3 else (1,5,20)):
        o,_=cell(N,rs,dim,z,qmax=9 if dim==3 else 14)
        print('%dD N %3d zeta %d rs %4.1f RPA %.6f  missing %%: '%(dim,N,z,rs,o['RPA'])+' '.join('%s %.2f'%a for a in shares(o).items()),flush=True)
