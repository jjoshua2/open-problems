import sys,glob,numpy as np
for t in sys.argv[2:]:
    n=int(sys.argv[1]);e=np.concatenate([np.load(f)['e'] for f in sorted(glob.glob(f'{t}.json.blocks/[0-9]*_*.npz'))]).reshape(-1,128);m=np.median(e);d=(e-m);s=1.4826*np.median(abs(d));a=np.sort(abs(d).ravel())[::-1];hill=lambda k:k/np.log(a[:k]/a[k]).sum()
    i=np.argsort(-abs(d).ravel())[:10];print(t,'E %.1f'%(e.mean()/n*1e6),'robust sd %.4f sd %.4f'%(s,e.std()),'hill k=30,66,130,256,512:',[round(hill(k),2) for k in(30,66,130,256,512)]);print('  largest (in robust sd):',[(round(float(d.ravel()[j]/s),0),int(j//128),int(j%128)) for j in i])
    for c in (6,10,20): w=np.clip(d,-c*s,c*s);print('  clipped at %d sd: %.1f'%(c,(m+w.mean())/n*1e6),end='')
    b=e.mean(1).reshape(32,-1).mean(1);r=np.random.default_rng(0);bs=[e[:,r.integers(128,size=128)].mean() for _ in range(2000)];print('\n  error: naive %.2f, over chains %.2f, bootstrap 68%% half-width %.2f'%(e.std()/e.size**.5/n*1e6,e.mean(0).std(ddof=1)/128**.5/n*1e6,(np.quantile(bs,.84)-np.quantile(bs,.16))/2/n*1e6))
