import sys,glob,numpy as np
for t in sys.argv[1:]:
    fs=sorted(glob.glob(f'sc/{t}.json.blocks/smp_*.npz'));la=np.array([np.load(f)['la'].reshape(-1) for f in fs])
    es=sorted(glob.glob(f'sc/{t}.json.blocks/[0-9]*_*.npz'));e=np.concatenate([np.load(f)['e'] for f in es]);e=e[:la.size].reshape(-1,la.shape[1])/58*1e6
    print(t,la.shape,e.shape,'mean',e.mean().round(1));T=len(la);h=T//2
    m=la.mean(0);s=la.std();print('sd within',la.std(0).mean().round(2),'sd of chain means',m.std().round(2),'top chains',np.sort(m-m.mean())[-6:].round(2))
    x=la-la.mean();n=min(T,200);ac=[(x[:T-k]*x[k:]).mean()/(x*x).mean() for k in range(0,n,1)];print('autocorr of logpsi at 1,5,10,20,50,100:',[round(ac[k],3) for k in (1,5,10,20,50,100) if k<n],'IAT~',round(1+2*sum(a for a in ac[1:] if a>.02),1))
    ce=e.mean(0);print('corr chain mean e, logpsi',np.corrcoef(ce,m)[0,1].round(2),'sd chain mean e',ce.std().round(1),'expected',(e.std()/np.sqrt(T)).round(1))
    top=m>np.quantile(m,.9);print('e of top-10% chains',ce[top].mean().round(1),'others',ce[~top].mean().round(1))
    print('first half/second half logpsi',la[:h].mean().round(2),la[h:].mean().round(2),'e',e[:h].mean().round(1),e[h:].mean().round(1))
