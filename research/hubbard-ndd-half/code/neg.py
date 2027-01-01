import numpy as np
from scan import build, gs, ratio

def report(L, bc, nup, ndn, Us):
    Dv,Ndd,ends,K=build(L,bc,nup,ndn)
    print(f'== {bc}{L} nup={nup} ndn={ndn} dim={len(Dv)}', flush=True)
    for U in Us:
        e,v=gs(K,Dv,U,k=3)
        nd,D,r=ratio(v[:,0],Ndd,Dv)
        gaps=' '.join(f'{x:.6f}' for x in e)
        print(f'  U={U:6} r={r:.6f} Ndd={nd:.5f} D={D:.5f} E={e[0]:.6f} evals {gaps}', flush=True)

Us=[-8,-4,-2,-1,-0.5,0,0.5,1,2,4,8]
for L,bc in [(4,'O'),(4,'P'),(6,'O'),(6,'P'),(8,'O'),(8,'P')]:
    report(L,bc,L//2,L//2,Us)
