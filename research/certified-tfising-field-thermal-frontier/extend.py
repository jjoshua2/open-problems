from fractions import Fraction as F
from math import factorial,ceil,comb
import json,sys
from pathlib import Path
def run(a,targets):
 h=F(a['h']);B=F(a['B']);S=a['scale'];M=a['M'];eps=F(a['eps']);n=4096;Wmax=14
 z=[];w=[];ez=[];ew=[]
 for k,(v,u)in enumerate(zip(a['partition_trace'],a['cross_trace'])):
  fac=F(1,factorial(k));z.append(F(v,n*S)*fac);ez.append(k*eps*fac)
  w.append(F(u,n*S)*F(k*Wmax,B)*fac);ew.append(F(3*k+1,2)*eps*F(k*Wmax,B)*fac if k else F(0))
 def ev(p,x):
  y=F(0)
  for a in reversed(p):y=y*x+a
  return y
 out=[]
 for t,c in targets:
  t,c=F(t),F(c);x=B/t;ee=F(3)**ceil(x);rz=ee*x**(M+1)/factorial(M+1);rq=Wmax/t*ee*x**M/factorial(M)
  Z=ev(z,x);Q=ev(w,x);e=ev(ez,x)+rz;f=ev(ew,x)+rq
  if Z<=e:print('extension',h,t,'precision nonwin',flush=True);out.append({'T':str(t),'status':'precision nonwin'});continue
  lo,hi=min((Q-f)/(Z-e),(Q-f)/(Z+e),(Q+f)/(Z-e),(Q+f)/(Z+e)),max((Q-f)/(Z-e),(Q-f)/(Z+e),(Q+f)/(Z-e),(Q+f)/(Z+e))
  print('extension',h,t,float(lo),float(hi),flush=True)
  r={'T':str(t),'q':[str(lo),str(hi)],'Rz':str(rz),'Rq':str(rq),'c':str(c)}
  if hi>=c:out.append(r);continue
  H=[c*(a-e)-(b+f)for a,b,e,f in zip(z,w,ez,ew)];H.append(-c*ee/factorial(M+1)-F(Wmax,B)*ee/factorial(M));G=1<<100;v=[(a*x**k*G).__floor__()for k,a in enumerate(H)]
  deg=M+1;den=[comb(deg,k)for k in range(deg+1)];minval=None
  for i in range(deg+1):
   C=1;val=0
   for k in range(i+1):
    val+=v[k]*C//den[k]
    if k<i:C=C*(i-k)//(k+1)
   minval=val if minval is None else min(minval,val)
  if minval>0:r['cover']=str(F(minval,G));r['tail_kind']='variable x^(M+1)';print('extension cover PASS',h,t,c,flush=True)
  else:print('extension cover nonwin',h,t,flush=True)
  out.append(r)
 return out
if __name__=='__main__':
 targets={'3':[('1.82','.999'),('1.825','.999'),('1.83','.999')],'7/2':[('.35','.999'),('.375','.999'),('.4','.92'),('.45','.92')],'4':[('.2','.999'),('.22','.999'),('.23','.999'),('.24','.75'),('.25','.7'),('.27','.7')],'2':[('2.269','.999'),('2.2','.999')]}
 ans={}
 for fn in sorted(Path('.').glob('rows_*.json')):
  a=json.load(open(fn));h=a['h'];ans[h]=run(a,targets[h])
 json.dump(ans,open('extensions.json','w'),sort_keys=True)
