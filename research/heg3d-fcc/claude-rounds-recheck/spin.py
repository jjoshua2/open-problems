import sys,numpy as np
np.set_printoptions(linewidth=200,suppress=True,precision=1)
rs=int(sys.argv[1]); n=274; A=np.array([[0,1,1],[1,0,1],[1,1,0]],float)*(4*np.pi/3*n*rs**3/2)**(1/3); Ai=np.linalg.inv(A); S=np.array([[i,j,k] for i in(-1,0,1) for j in(-1,0,1) for k in(-1,0,1)])@A
sp=np.arange(n)<137; iu=np.triu_indices(n,1); same=(sp[:,None]==sp[None])[iu]
def D(x):
    o=[]
    for r in x.reshape(-1,n,3):
        d=(r[:,None]-r[None])[iu]; d=d-np.round(d@Ai)@A; q=np.linalg.norm(d,axis=1)
        for s in S: q=np.minimum(q,np.linalg.norm(d+s,axis=1))
        o.append(((q<2*rs)&~same).sum()*1.-((q<2*rs)&same).sum())
    return np.array(o)
z=np.load(f'runs/fresh_{rs}.ck.npz'); e,b=z['e'],z['bank']; O=np.array([D(k[:,:-1]) for k in b]); X=D(np.load(f'/home/claude/q15/runs/h274_{rs}.npz')['X'][:350:3]); se=lambda q:q.std(-1)/q.shape[-1]**.5
print(f'rs {rs} opposite minus same pairs within 2 rs: plain starts {X.mean():.1f} +- {se(X):.1f}\n  by bank (160 moves apart) stored',O[:,:64].mean(1),'random',O[:,64:].mean(1),'+-',se(O[:,64:]).mean().round(1),'\n  spread over chains %.1f, persistence first to last bank %.2f, corr with chain energy %.2f'%(O.std(),np.corrcoef(O[0],O[-1])[0,1],np.corrcoef(O.mean(0),e.mean(0))[0,1]))
