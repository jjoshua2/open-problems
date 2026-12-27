import numpy as np, pair
c=pair.dirac(2,2,1,-1)
f=c.f
x=np.array([-1,-1,1,1,1,1,-1,-1,1,-1,1,-1])
def amp(x, mode):
    up=np.nonzero(x>0)[0]; dn=np.nonzero(x<0)[0]
    d=np.linalg.det(f[np.ix_(up,dn)])
    if mode=='up': d *= (-1)**int(up.sum())
    if mode=='dn': d *= (-1)**int(dn.sum())
    if mode=='both': d *= (-1)**int(up.sum()+dn.sum())
    return d
o,r,e=c.probe(x[None].astype(np.int32), pair.HOST)
for mode in ['none','up','dn']:
  bad=0; tot=0
  for bb,(i,j) in enumerate(zip(c.bi,c.bj)):
    i,j=int(i),int(j)
    if x[i]==x[j]: continue
    y=x.copy(); y[i],y[j]=y[j],y[i]
    rr=amp(y,mode)/amp(x,mode)
    tot+=1
    if abs(rr-r[0,bb,0])>1e-8*max(1,abs(rr)): bad+=1
  print(mode,'mismatches',bad,'/',tot)
