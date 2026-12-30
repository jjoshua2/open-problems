import sys,numpy as np
np.set_printoptions(linewidth=200,suppress=True,precision=2)
root='/home/claude/rold/qmbl-gas-rounds-spin'; sys.path[:0]=[root+'/train',root]
from engine import Engine
rs=40; n=274; A=np.array([[0,1,1],[1,0,1],[1,1,0]],float)*(4*np.pi/3*n*rs**3/2)**(1/3); Ai=np.linalg.inv(A); S=np.array([[i,j,k] for i in(-1,0,1) for j in(-1,0,1) for k in(-1,0,1)])@A
sp=np.arange(n)<137; same=sp[:,None]==sp[None]; iu=np.triu_indices(n,1)
def feats(x):
    o=[]
    for r in x.reshape(-1,n,3):
        d=(r[:,None]-r[None])[iu]; d=d-np.round(d@Ai)@A; q=np.linalg.norm(d,axis=1)
        for s in S: q=np.minimum(q,np.linalg.norm(d+s,axis=1))
        q/=rs; sm=same[iu]; h=lambda m:np.histogram(q[m],[0,.8,1.1,1.4,1.7,2.0,2.4])[0]
        o.append(np.r_[h(sm),h(~sm),(1/q).sum()/n])
    return np.array(o)
z=np.load('runs/fresh_40.ck.npz'); e=z['e']; b=z['bank']; T=len(e); 
B=e[:T//6*6].reshape(6,-1,128).mean(1); print('six block means, stored',B[:,:64].mean(1),'random',B[:,64:].mean(1)); m=e.mean(0)
s1,s2=e[::2].mean(0),e[1::2].mean(0); print('corr of even and odd passes %.2f'%np.corrcoef(s1,s2)[0,1]); print('sorted walker means',np.sort(m)[::8])
F=np.mean([feats(k[:,:-1]) for k in b],0); nm=['same<%s'%c for c in ('.8','1.1','1.4','1.7','2','2.4')]+['opp<%s'%c for c in ('.8','1.1','1.4','1.7','2','2.4')]+['coul']
print('corr of features with walker mean',dict(zip(nm,[round(np.corrcoef(F[:,i],m)[0,1],2) for i in range(F.shape[1])])))
print('features stored',F[:64].mean(0)); print('features random',F[64:].mean(0)); print('se             ',F.std(0)/8); X=np.load('/home/claude/q15/runs/h274_40.npz')['X'][:128]; print('plain positions',feats(X).mean(0))
E=Engine(dict(model='HEG3D',lattice='fcc',n_sites=274,boundary='P',params=dict(N_up=137,N_dn=137,rs=40,twist='Gamma')),dict(np.load('/home/claude/rq/research/heg3d-fcc/claude-q15-rounds/states/fcc_274_P_137_137_40/params.npz')),'double')
L=np.array([E.run(dict(np.load('/home/claude/rq/research/heg3d-fcc/claude-q15-rounds/states/fcc_274_P_137_137_40/params.npz')),k[:,:-1].copy())[0] for k in b]); print('log|psi| stored %.2f random %.2f se %.2f corr with walker mean %.2f'%(L[:,:64].mean(),L[:,64:].mean(),L.mean(0).std()/8,np.corrcoef(L.mean(0),m)[0,1]),'by bank',L.mean(1))
