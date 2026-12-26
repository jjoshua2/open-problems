import numpy as np,itertools,math,json
from scipy.optimize import minimize
def data(L,N):
 c=np.cos(np.arange(L)*2*np.pi/L)*2
 sig=[abs(-c[x]-c[y])for x in range(L)for y in range(L)if (x,y)<((x+L//2)%L,(y+L//2)%L)]
 cnt={}
 for x in sig:cnt[round(x,10)]=cnt.get(round(x,10),0)+1
 sv=np.array(sorted(cnt));ns=np.array([cnt[x]for x in sv]);ksum=np.sort(sig)[::-1][:N].sum()
 A=[];B=[]
 for n in itertools.product(*(range(i+1)for i in ns)):
  if sum(n)!=N:continue
  for p in itertools.product(*(range(i+1) if s else (0,)for i,s in zip(n,sv))):
   A.append(np.array(n)-np.array(p));B.append(p)
 A=np.array(A);B=np.array(B);D=ksum+(B-A)@sv
 return sv,A,B,D
out={}
for L,N,vals in [(6,13,[.0115,.1,.4341,.75,1.5,3,5.21,8,12,16,22]),(8,32,[8,11.3,14,18,21,25,30,40])]:
 sv,A,B,D=data(L,N);witness=[]
 for target in vals:
  def obj(z):
   w=np.r_[1,np.exp(z[:-1])];b=np.exp(z[-1]);ss=A@w+B@(1/w);sq=A@(w*w)+B@(1/(w*w));Y=N+ss*ss-sq;return (np.max(Y-b*D)+b*target)*4/L**4
  starts=[np.r_[-k*np.ones(len(sv)-1), np.log(b)]for k,b in [(1,64),(.5,16)]]
  res=min((minimize(obj,z,method='Powell',bounds=[(-4,0)]*(len(sv)-1)+[(-4,8.5)],options={'maxiter':70,'xtol':1e-4,'ftol':1e-6})for z in starts),key=lambda r:r.fun)
  w=np.rint(np.r_[1,np.exp(res.x[:-1])]*1000).astype(int).tolist();b=round(np.exp(res.x[-1])*1000)
  y=obj(np.r_[np.log(np.array(w[1:])/1000),np.log(b/1000)])
  witness.append({'target':target,'w':w,'slope':b,'screen':y});print(L,target,y,w,b,flush=True)
 out[str(L)]=witness
print('WITNESS',json.dumps(out,separators=(',',':')))
