import pickle,numpy as np
def load(f,nc):
    d=pickle.load(open(f,'rb'))['v']; b=lambda k: np.concatenate([np.real(np.asarray(x)).reshape(nc,-1) for x in d[k]],1)
    return b('e_b'),b('l_b')
for f,nc,L in (('offck_176a.pkl',64,384),('offck_132_1.pkl',64,288),('offck_120_1.pkl',64,288),('offck_132_2.pkl',128,288),('offck_120_2.pkl',128,288)):
    e,l=load(f,nc); e=e/L; T=e.shape[1]; t=(np.arange(T)-(T-1)/2)/T
    for nm,x in (('E',e),('logpsi',l)):
        s=(x*t).sum(1)/(t*t).sum(); m=x.mean(1); B=x[:,:T//16*16].reshape(nc,16,-1).mean(2); r=B-B.mean(0); rho=[(r[:,k:]*r[:,:16-k]).mean()/ (r*r).mean() for k in (1,2,4)]
        a,b=x[:,:T//10].mean(1),x[:,T//2:].mean(1); print(f,nm,'slope over run %.6f(%.6f) z %.2f'%(s.mean(),s.std(ddof=1)/nc**.5,s.mean()/s.std(ddof=1)*nc**.5),'geweke %.2f'%((a.mean()-b.mean())/np.hypot(a.std(ddof=1),b.std(ddof=1))*nc**.5),'block corr lag1,2,4',np.round(rho,3))
