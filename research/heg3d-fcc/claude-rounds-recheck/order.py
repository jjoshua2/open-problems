import sys,numpy as np
np.set_printoptions(linewidth=200,suppress=True,precision=2)
rs=int(sys.argv[1]); n=274; A=np.array([[0,1,1],[1,0,1],[1,1,0]],float)*(4*np.pi/3*n*rs**3/2)**(1/3); R=2*np.pi*np.linalg.inv(A).T
h=np.array([[i,j,k] for i in range(-9,10) for j in range(-9,10) for k in range(-9,10) if (i,j,k)>(0,0,0)]); K=h@R; q=np.linalg.norm(K,axis=1)*rs; K=K[(q<5.5)]; q=q[q<5.5]
def peaks(x):
    r=x.reshape(-1,n,3); o=[]
    for w in r:
        ph=np.exp(1j*(w@K.T)); u,d=ph[:137].sum(0),ph[137:].sum(0); sc=abs(u+d)**2/n; ss=abs(u-d)**2/n; o.append((sc.max(),q[sc.argmax()],ss.max(),q[ss.argmax()],np.sort(ss)[-6:].mean(),ss.argmax()))
    return np.array(o)
z=np.load(f'runs/fresh_{rs}.ck.npz'); b=z['bank']; m=z['e'].mean(0); P=[peaks(k[:,:-1]) for k in b]; s=np.mean([p[:,2] for p in P],0); c=np.mean([p[:,0] for p in P],0)
print('rs',rs,'charge peak stored %.2f random %.2f | spin peak stored %.2f random %.2f at k rs %.2f'%(c[:64].mean(),c[64:].mean(),s[:64].mean(),s[64:].mean(),np.median(P[-1][:,3])))
print(' corr of walker energy with spin peak %.2f, with charge peak %.2f'%(np.corrcoef(m,s)[0,1],np.corrcoef(m,c)[0,1])); same=np.mean([(P[i][:,5]==P[i+1][:,5]).mean() for i in range(len(P)-1)]); print(' same leading spin wave after 160 moves in %.2f of chains'%same,'| spin peak persistence corr %.2f'%np.corrcoef(P[0][:,2],P[-1][:,2])[0,1])
i=np.argsort(s); 
for nm,j in (('lowest third',i[:43]),('middle',i[43:85]),('highest third',i[85:])): print('  spin peak',nm,'%.1f energy %.2f +- %.2f'%(s[j].mean(),m[j].mean(),m[j].std()/len(j)**.5),'random share %.2f'%(j>=64).mean())
X=np.load(f'/home/claude/q15/runs/h{n}_{rs}.npz')['X']; p=peaks(X[:128]); print(' plain-state positions: spin peak %.2f charge peak %.2f'%(p[:,2].mean(),p[:,0].mean()))
