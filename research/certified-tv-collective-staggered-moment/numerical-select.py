import numpy as np,itertools,json,sys
from fractions import Fraction as F
from collections import Counter
def data(L,N):
 c=np.cos(np.arange(L)*2*np.pi/L)*2
 sig=[abs(-c[x]-c[y])for x in range(L)for y in range(L)if (x,y)<((x+L//2)%L,(y+L//2)%L)]
 cnt=Counter(round(x,10)for x in sig);sv=np.array(sorted(cnt));ns=np.array([cnt[x]for x in sv]);ksum=np.sort(sig)[::-1][:N].sum()
 A=[];B=[]
 for n in itertools.product(*(range(i+1)for i in ns)):
  if sum(n)!=N:continue
  for p in itertools.product(*(range(i+1) if s else (0,)for i,s in zip(n,sv))):
   A.append(np.array(n)-np.array(p));B.append(p)
 A=np.array(A);B=np.array(B);D=ksum+(B-A)@sv
 return sv,A,B,D
budgets=[json.loads(sys.argv[1]),json.loads(sys.argv[2])];extra=json.loads(sys.argv[3]);out={}
for L,N,bud in [(6,13,budgets[0]),(8,32,budgets[1])]:
 sv,A,B,D=data(L,N);dd=np.array([float(F(x['Kdeficit']))for x in bud])
 best=np.full(len(dd),4*N*N/L**4);choice=[None]*len(dd);candidates=set()
 for power in [0,.25,.5,1,2]:
  for u in [.05,.075,.1,.15,.2,.25,.3,.35,.4,.45,.5,.55,.6,.65,.7,.75,.8,.85,.9,.95,1]:
   w=np.rint(1000*np.exp(np.log(u)*np.where(sv>0,np.maximum(sv,.001)**power,0))).astype(int)
   if min(w)<10:continue
   for b in [0,2,4,6,8,10,12,16,20,24,32,40,48,64,80,96,128,160,192,256,320,384,512,768,1024,2048]:
    candidates.add((tuple(w.tolist()),1000*b))
 for r in extra[str(L)]:candidates.add((tuple(r['w']),r['slope']))
 # exact row space, batched per weight avoids repeated matrix products
 grouped={}
 for w,b in candidates:grouped.setdefault(w,[]).append(b)
 for w,bs in grouped.items():
  W=np.array(w)/1000;ss=A@W+B@(1/W);sq=A@(W*W)+B@(1/(W*W));Y=N+ss*ss-sq
  bs=np.array(bs);intercept=np.max(Y[None,:]-(bs[:,None]/1000)*D[None,:],axis=1)
  vals=4*(intercept[:,None]+(bs[:,None]/1000)*dd[None,:])/L**4
  for k in range(len(dd)):
   j=np.argmin(vals[:,k])
   if vals[j,k]<best[k]:best[k]=vals[j,k];choice[k]=(w,int(bs[j]))
 sel=sorted(set(c for c in choice if c is not None));out[str(L)]=[dict(w=w,slope=b)for w,b in sel]
 for k,r in enumerate(bud):
  if r['T'] in ('0','1/20','1/10','1/5'):print(L,r['V'],r['T'],dd[k],best[k],choice[k],flush=True)
 print('selected',L,len(sel),flush=True)
print('WITNESS',json.dumps(out,separators=(',',':')))
