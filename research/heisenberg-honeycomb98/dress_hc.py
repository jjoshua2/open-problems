import sys, json, numpy as np, time
sys.path.insert(0, 'repo/research/lattice-energy-factor')
import pair, dress
g=np.load('geom.npz'); nn=g['nn'].astype(np.int32); N=98
hop=np.zeros((N,N))
for i,j in nn: hop[i,j]=hop[j,i]=-1
e,v=np.linalg.eigh(hop)
f=np.ascontiguousarray(v[:,:49]@v[:,:49].T)
if len(sys.argv)>1:
    f=np.ascontiguousarray(np.load(sys.argv[1])['f'])
c=pair.Cell(N,nn,1.,f)
x=c.start(32,3)
t0=time.time()
r,x=dress.forecast(c,x,seed=11,T=300,burn=200)
k=int(np.argmin([q[1] for q in r['table']]))
print('host', r['host'], r['host_se'], 'var/N', r['var_per_site'])
print('t E/N se ESS gain gain_se')
for q in r['table']: print(' ', ' '.join(f'{z:.6f}' for z in q))
t=r['table'][k][0]
print('best t', t, 'forecast', r['host']-r['table'][k][4])
# direct
x2=np.concatenate([x]*2)[:64]
x2,o,a,_=c.run(x2, pair.factor(t, r['m'], r['q']), 77, 300, 80, 2)
m,se=pair.mean_se(o[...,3])
print(f'direct dressed {m/N:.8f} +- {se/N:.2e} per site SS; Pauli {4*m:.6f} +- {4*se:.6f}; acc {a.mean():.3f}; {time.time()-t0:.1f}s')
np.savez('runs/dressed_host.npz', f=f, t=t, m=r['m'], q=r['q'], x=x2)
json.dump(dict(host=r['host'], t=float(t), m=r['m'], q=r['q'], direct=m/N, direct_se=se/N), open('runs/dressed_host.json','w'), indent=1)
