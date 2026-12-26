import numpy as np,itertools,math
# screen all half sector singly rows; no branch
def data(L,N):
 c=np.cos(np.arange(L)*2*np.pi/L)*2
 sig=[abs(-c[x]-c[y])for x in range(L)for y in range(L)if (x,y)<((x+L//2)%L,(y+L//2)%L)]
 cnt={}
 for x in sig:cnt[round(x,10)]=cnt.get(round(x,10),0)+1
 sv=np.array(sorted(cnt));ns=np.array([cnt[x]for x in sv]);ksum=np.sort(sig)[::-1][:min(N,L*L//2)].sum()
 A=[];B=[]
 for n in itertools.product(*(range(i+1)for i in ns)):
  if sum(n)!=N:continue
  for p in itertools.product(*(range(i+1) if s else (0,)for i,s in zip(n,sv))):
   A.append(np.array(n)-np.array(p));B.append(p)
 A=np.array(A);B=np.array(B);m=A+B
 D=ksum+(B-A)@sv
 return sv,A,B,D
for L,N in [(6,13),(8,32)]:
 sv,A,B,D=data(L,N);print(L,N,len(D),sv,flush=True)
 # K deficit from known U and C secs; half estimates V1~13,V2~25,V4~40
 vals=[.01,.1,.5,1,2,4,8,12,16] if L==6 else [3,6,10,13,16,20,25,30,40]
 best=[(1,None)for d in vals]
 for power in [0,.25,.5,1,2,4]:
  for u in [.05,.1,.2,.3,.4,.5,.6,.7,.8,.9,1.]:
   # rational later use weights 1/(1+b*s), optionally constant; pilot exponential
   weights=np.exp(-(-np.log(u))*np.where(sv>0,np.maximum(sv,0.001)**power,0))
   sums=A@weights+B@(1/weights);sq=A@(weights**2)+B@(1/weights**2);Y=N+sums*sums-sq
   # min over slope b; use exact hull eventually.
   for slope in [0,2,4,8,12,16,24,32,48,64,96,128,192,256,384,512,768,1024,2048,4096]:
    intercept=np.max(Y-slope*D)
    for k,dd in enumerate(vals):
     v=4*(intercept+slope*dd)/(L**4)
     if v<best[k][0]:best[k]=(v,(power,u,slope,intercept))
 print(list(zip(vals,best)),flush=True)
