import sys,time,numpy as np
np.set_printoptions(linewidth=200,suppress=True,precision=2)
root='/home/claude/rold/qmbl-gas-rounds-spin'; sys.path[:0]=[root+'/train',root]
from engine import Engine
rs=int(sys.argv[1]); n=274; p=dict(np.load(f'/home/claude/rq/research/heg3d-fcc/claude-q15-rounds/states/fcc_274_P_137_137_{rs}/params.npz')); E=Engine(dict(model='HEG3D',lattice='fcc',n_sites=n,boundary='P',params=dict(N_up=137,N_dn=137,rs=rs,twist='Gamma')),p,'double')
x=np.load(f'runs/fresh_{rs}.ck.npz')['x'][::4]; W=len(x); r=np.random.default_rng(3); la=E.run(p,x)[0]; t=time.time()
A=np.array([[0,1,1],[1,0,1],[1,1,0]],float)*(4*np.pi/3*n*rs**3/2)**(1/3); Ai=np.linalg.inv(A)
for kind in ('any pair','near pair'):
    a=[];d=[]
    for k in range(12):
        y=x.reshape(W,n,3).copy()
        for w in range(W):
            i=r.integers(137)
            if kind=='any pair': j=137+r.integers(137)
            else: q=y[w,137:]-y[w,i]; q=np.linalg.norm(q-np.round(q@Ai)@A,axis=1); j=137+r.choice(np.argsort(q)[:4])
            y[w,[i,j]]=y[w,[j,i]]
        l=E.run(p,y.reshape(W,-1))[0]; d+=list(l-la)
    d=np.array(d); print('rs',rs,kind,'mean acceptance %.4f'%np.minimum(1,np.exp(2*d)).mean(),'log|psi| change quantiles',np.quantile(d,[.05,.25,.5,.75,.95,1]),'t %.0f'%(time.time()-t),flush=True)
