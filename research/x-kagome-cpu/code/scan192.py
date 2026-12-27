import time, json, numpy as np, pair, second
t0=time.time()
L=8
c=pair.dirac(L,L)
x=np.load('start8.npy')
C=len(x)
x,o,a,xs=c.run(x,pair.HOST,21,60,120,2,0,mode=0)
m=float(o[...,0].mean()); q=1.5*float(np.median(o[...,1]))
print('host', o[...,0].mean()/c.N, 'm', m, 'q', q, 'median R', np.median(o[...,1]), time.time()-t0)
X=xs.reshape(-1,c.N)
# first order reweight scan from host samples: use stored EL of dressed? compute local energy of dressed by probe? use run full
np.savez('host8.npz', x=X, EL=o[...,0].reshape(-1), R=o[...,1].reshape(-1))
# second order tables
nr=second.near(c,-1)
sub=X[::4]
T=second.table2(c,nr,sub)
w=float(np.median(T[:,-1,2])); k=4*float(np.median(np.abs(T[:,-1,2]-w)))
print('tables', sub.shape, 'w', w, 'k', k, time.time()-t0)
np.savez('tab8.npz', T=T, X=sub)
tw=[0.25,m,q,0.0,w,0.25,0.0,k]
one=second.tune(c,T,sub,tw,C,start=[0.25,m,np.log(q),0.0,np.log(k)],free=(0,))
two=second.tune(c,T,sub,tw,C,free=(0,3))
print('first', one[1:], np.round(one[0],5))
print('second', two[1:], np.round(two[0],5))
json.dump(dict(m=m,q=q,w=w,k=k,first=list(map(float,one[0])),second=list(map(float,two[0])),firstE=one[1],secondE=two[1]), open('scan8.json','w'), indent=1)
print('time', time.time()-t0)
