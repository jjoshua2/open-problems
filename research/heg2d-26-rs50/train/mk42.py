import sys;sys.argv=['x']
from vmc import *
s=dict(np.load('states/square_42_P_21_21_50/params.npz'))
c=make_cfg(layers=3,K=10,npw=6,rs=50.,nup=21,ndn=21);E=Engine(c,s);x=start_walkers(c,1024,3);cap=25*(5/50)**1.55
for t,n in ((.02,100),(.1,100),(.3,100),(1,600)): x,a=E.sample(s,x,t*60.,n,cap,int(t*100))
e=E.energy(s,x)[0]/42*1e6;print(a,np.median(e),e.std(),(abs(e-np.median(e))>800).sum());np.savez('src42.npz',x=x,**s)
