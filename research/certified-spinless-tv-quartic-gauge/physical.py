from fractions import Fraction as F
from itertools import product
from math import isqrt,comb
from pathlib import Path
import json
# Independent exact Q(sqrt2) algebra as tuples, no shared author module.
def add(*vs):return tuple(sum(x[i]for x in vs)for i in range(2))
def scale(x,a):return (x[0]*a,x[1]*a)
def mul(x,y):return(x[0]*y[0]+2*x[1]*y[1],x[0]*y[1]+x[1]*y[0])
def sign(z):
 a,b=z
 if a*b>=0:return (1 if a+b>0 else -1 if a+b<0 else 0)
 return (1 if a>0 else -1)*(1 if a*a>2*b*b else -1)
cos=[(F(1),0),(0,F(1,2)),(0,0),(0,F(-1,2)),(-1,0),(0,F(-1,2)),(0,0),(0,F(1,2))]
sin=[cos[(2-x)%8]for x in range(8)]
def eps(k):return scale(add(cos[k[0]],cos[k[1]]),-2)
root=isqrt(2*10**50);lo=F(root,10**25);hi=F(root+1,10**25);assert lo*lo<2<hi*hi
def rangeQ(z):a,b=z;return min(a+b*lo,a+b*hi),max(a+b*lo,a+b*hi)
es=[eps(k)for k in product(range(8),repeat=2)]
neg=[e for e in es if sign(e)<0];zeros=[e for e in es if sign(e)==0];assert len(neg)==25 and len(zeros)==14
K=scale(add(*neg),F(1,64));assert F('-0.791053391')<=rangeQ(K)[0]
print('free Fourier exact negative25 zero14, half and global free minimum',K,rangeQ(K))
rows=[]
for r in json.load(open('author/slater-trials.json')):
 v=F(r['V']);os=r['orbital'];covered=set();K=(0,0);g=[(0,0),(0,0)];im=[(0,0),(0,0)];m=F(0)
 for o in os:
  k=tuple(o['k']);kp=tuple(o['kQ']);assert kp==tuple((x+4)%8 for x in k) and k not in covered and kp not in covered
  covered.update([k,kp]);e=eps(k);assert sign(e)<=0
  c,s=F(o['c']),F(o['s']);assert c*c+s*s==1 and c>=0 and s>=0
  if o['r'] is None:assert e==(0,0) and c==0 and s==1
  else:
   q=F(o['r']);a=(1-q*q)/(1+q*q);b=2*q/(1+q*q);assert a*a+b*b==1 and c==a*a-b*b and s==2*a*b
  K=add(K,scale(e,c));m+=s
  for j in range(2):g[j]=add(g[j],scale(cos[k[j]],c));im[j]=add(im[j],scale(sin[k[j]],c))
 assert len(covered)==64 and len(os)==32 and im==[(0,0),(0,0)]
 K=scale(K,F(1,64));g=[scale(x,F(1,64))for x in g];m/=64
 assert K==scale(add(*g),-2)
 # density parity m, nearest cross orbital interference cancels since opposite eta, exact Wick.
 I=add((F(1,2)-2*m*m,0),scale(mul(g[0],g[0]),-1),scale(mul(g[1],g[1]),-1))
 E=add(K,scale(I,v));assert E==tuple(map(F,r['E'])) and K==tuple(map(F,r['K'])) and I==tuple(map(F,r['I']))
 U=F(r['U']);assert U>=rangeQ(E)[1]
 rows.append(dict(V=str(v),U=str(U),square_order_lower=str(1-8*(U-F(-91807,300000))/(v-2))))
 print('independent Fourier Slater',v,'U',U,'ground M2 & Pr cap',float(F(rows[-1]['square_order_lower'])))
# canonical entropy denominator fixed exact half; global GC centered by previously audited Majorana theorem.
def exp_lower(x,n):
 t=F(1);s=t
 for j in range(1,n+1):t*=x/j;s+=t
 return s
assert exp_lower(64*F(658,1000),150)>comb(64,32)
assert exp_lower(F(7,10),10)>2
L={1:F(-51507572943109,10**14),2:F(-91807,300000),4:F(-849311,4800000)}
Uold={1:-F(285097013,625000000),2:-F(2891613809,10**10),4:-F(1597047107,10**10)}
oldL={1:-F(2541499086547,4800000000000),2:-F(1603097,4800000),4:-F(71337,400000)}
ground4=1-8*(Uold[4]-L[2])/2
thermal4=1-8*(Uold[4]+F(658,1000)*F(31,200)-L[2])/2
nonwin4=1-8*(Uold[4]+F(658,1000)*F(4,25)-L[2])/2;assert thermal4>0>nonwin4
def m2(v,k,T):
 c=1-2*(Uold[v]+F(7,10)*T-L[k])/(v-k)
 return max(F(1,64),(1+4*c)/64,8*c/64,1-8*(Uold[v]+F(7,10)*T-L[k])/(v-k))
ground2=m2(2,1,F(0));assert abs(float(ground2)-.0685214128672)<1e-12
assert F(rows[0]['square_order_lower'])<0 and F(rows[1]['square_order_lower'])>0 and F(rows[2]['square_order_lower'])>0
print('V4 ground M2 and Pr',ground4,float(ground4),'canonical T.155',thermal4,float(thermal4),'.16 nonwin',float(nonwin4))
print('V2 finite ground',ground2,float(ground2),'GC T0.1,0.2,0.3',*[float(m2(2,1,t))for t in [F('.1'),F('.2'),F('.3')]])
out=dict(lower={str(k):str(v)for k,v in L.items()},storage_total={str(k):str(v*64)for k,v in L.items()},prior={str(k):str(v)for k,v in oldL.items()},V4_ground=str(ground4),V4_T155_canonical=str(thermal4),V4_T160_nonwin=str(nonwin4),V2_ground=str(ground2),V2_GC={str(t):str(m2(2,1,t))for t in [F('.1'),F('.2'),F('.3'),F('.5')]},off_catalog=rows)
Path('physical_rows.json').write_text(json.dumps(out,indent=2)+'\n')
