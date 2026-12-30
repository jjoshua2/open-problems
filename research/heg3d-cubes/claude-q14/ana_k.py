import numpy as np,sys
for f in sys.argv[1:]:
    z=np.load(f); tl=np.concatenate(list(z['s_tl']),1); tg=np.concatenate(list(z['s_tg']),1); e=np.concatenate(list(z['s_e']),1); d=(tl-tg); N=tg.size; m=np.median(tg)
    print(f,tg.shape,'Tl %.4f Tg %.4f d %.4f +- %.4f'%(tl.mean(),tg.mean(),d.mean(),d.mean(1).std(ddof=1)/len(d)**.5),'med',m.round(3))
    print('  Tg tail N*P(>K)*(K)^1.5/N:',[(K,int((tg>K).sum()),round((tg>K).mean()*(K)**1.5,3)) for K in (3,5,8,12,20,40,80,160,400,1000)])
    print('  frac-below-node per block d:',np.round([d[:,i:i+64].mean() for i in range(0,d.shape[1],64)],3))
