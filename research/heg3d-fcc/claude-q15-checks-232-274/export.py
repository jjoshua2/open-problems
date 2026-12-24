import numpy as np, heg, json, os
PICK=json.load(open(os.path.dirname(os.path.abspath(__file__))+'/picks.json'))  # open shells: which +-G pairs of the last shell are filled
def gas(n,rs,lat='fcc'): g=heg.Gas(tuple(n),rs,lat=lat,pick=tuple(PICK.get(str(m)) for m in n)); g.noslope(); return g
def params(g,th):
    c=g.set(th); T=np.zeros((8,8)); T[heg.IU]=c[g.sl['T']]; T=T+np.triu(T,1).T
    mk=[np.round(k@g.A.T/2/np.pi) for k in g.ks]; return dict(m_up=mk[0],m_dn=mk[1],cap=np.array(g.cap),u_same=c[g.sl['up']],u_opp=c[g.sl['ua']],pc=c[g.sl['pc']],ps=c[g.sl['ps']],T=T,eta_same=c[g.sl['ep']],eta_opp=c[g.sl['ea']])
def inst(n,rs): r=int(rs) if rs==int(rs) else rs; u,d=n; return dict(model='HEG3D',lattice='fcc',n_sites=u+d,boundary='P',params=dict(N_up=u,N_dn=d,rs=r,twist='Gamma'),instance_id=f'HEG3D/fcc_{u+d}_P_{u}_{d}_{r}',rows=[])
def load(f,n,rs): z=np.load(f); return gas(n,rs),z['avg'],z
