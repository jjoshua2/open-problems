import numpy as np, heg, json
def params(g,th):
    c=g.set(th); T=np.zeros((8,8)); T[heg.IU]=c[g.sl['T']]; T=T+np.triu(T,1).T
    return dict(u_same=c[g.sl['up']],u_opp=c[g.sl['ua']],pc=c[g.sl['pc']],ps=c[g.sl['ps']],T=T,cap=np.array(g.cap),eta_same=c[g.sl['ep']],eta_opp=c[g.sl['ea']],bc=c[g.sl['bc']],bs=c[g.sl['bs']])
def inst(n,rs): r=int(rs) if rs==int(rs) else rs; return dict(model='HEG3D',lattice='sc',n_sites=n,boundary='P',params=dict(N_up=n//2,N_dn=n//2,rs=r,twist='Gamma'),instance_id=f'HEG3D/sc_{n}_P_{n//2}_{n//2}_{r}',rows=[])
def load(f,n,rs):
    z=np.load(f); g=heg.Gas(n,rs)
    if len(z['avg'])!=g.B.shape[1]: g.noslope()
    return g,z['avg'],z
