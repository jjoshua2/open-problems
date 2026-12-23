import sys, json, time, numpy as np; sys.path.insert(0,'/home/user/pair/research/lattice-energy-factor')
import pair, opt, big, vmc_soft as V
name,count=sys.argv[1],int(sys.argv[2]); t0=time.time(); D='/home/user/pair/research/lattice-energy-factor/data/'
if name.startswith('dirac'):
    L=int(name[5:]); c=pair.dirac(L,L); f=c.f+1e-6*np.random.default_rng(0).standard_normal(c.f.shape)*np.abs(c.f).max(); ext=(L,L); nbas=3
else:
    z=np.load(name if '/' in name else D+name+'.npz'); ext=tuple(int(v) for v in z['ext']); N,b,cells,nbas=opt.cluster(str(z['kind']),ext); c=pair.Cell(N,b,1.,z['f']); f=c.f
N,nb=c.N,len(c.bi); x,G0,G1=V.sample(N,c.bi,c.bj,c.J,f,chains=32,count=count,thin=2,burn=300,seed=5)
ks,P,nt=big.blocks(N,c.bi,c.bj,ext,nbas); full,out=big.scan(G0,G1,nb,ks,P)
e=G1[:,0,0]/N; print(name,N,f"E/N={e.mean():.5f}({e.std(ddof=1)/32**.5:.5f}) samples {32*count} {time.time()-t0:.0f}s")
for ch in 'ST':
    r=sorted((o for o in out if o[0]==ch),key=lambda o:o[2]); print(ch,'softest:',' '.join(f"{o[1]} {o[2]:.3f}({o[3]:.3f})" for o in r[:6]),' median',round(float(np.median([o[2] for o in r])),3))
np.savez('big_'+name.split('/')[-1].replace('.npz','')+'.npz',G0=G0.mean(0),G1=G1.mean(0))
