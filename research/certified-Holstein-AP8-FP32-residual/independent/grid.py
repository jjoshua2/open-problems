from pathlib import Path
from fractions import Fraction as F
import json,struct
z=Path('scatter.log').read_text().splitlines()
assert z[0].split()==['census','3108105','representatives','6845092','expanded','109359250','peak','1000000000000']
a=json.load(open('/tmp/ap8_m18_residual/moments.json'))
# independent orbit counts via Burnside generating functions
masks=[m for m in range(256) if m.bit_count()==4];counts=[0]*21
for s in [-1,1]:
 for t in range(8):
  p=[(s*i+t)%8 for i in range(8)]
  fix=sum(sum(((m>>i)&1)<<p[i] for i in range(8))==m for m in masks)
  seen=set();cycs=[]
  for i in range(8):
   if i in seen:continue
   c=0;j=i
   while j not in seen:seen.add(j);c+=1;j=p[j]
   cycs.append(c)
  f=[1]+[0]*20
  for c in cycs:
   for j in range(c,21):f[j]+=f[j-c]
  counts=[u+fix*v for u,v in zip(counts,f)]
assert all(x%16==0 for x in counts)
for r,(line,src,c) in enumerate(zip(z[2:23],a['ranks'],counts)):
 rank,expanded,*m=map(int,line.split())
 assert [rank,expanded,c//16]==[r,src['expanded'],src['rows']]
 assert m==list(map(int,src['moments']))
assert len(z[2:23])==21
m0,m1,m2,m3,m4,cross=map(int,z[23].split()[1:])
assert [m0,m1,m2,m3,m4,cross]==list(map(int,a['moments'])) and cross==m2
print('all 21 rank moments, Burnside counts, cross identity MATCH')
# Exact integer cross-products evaluate fixed coefficient grid, no floating arithmetic.
def evaluate(k):
 x=65536+46*k; y=k
 n=x*x*m0+2*x*y*m1+y*y*m2
 h=x*x*m1+2*x*y*m2+y*y*m3
 q=x*x*m2+2*x*y*m3+y*y*m4
 assert n>0 and n*q>=h*h
 # beta = -111/10; valid if -444*n-10*h > 0.
 d=4*n*(-444*n-10*h)
 if d<=0:return None
 return (10*(n*q-h*h),d,k,n,h,q)
valid=0;best=None;ties=[]
for k in range(-16384,16385):
 r=evaluate(k)
 if r is None:continue
 valid+=1
 if best is None or r[0]*best[1]<best[0]*r[1]:best=r;ties=[k]
 elif r[0]*best[1]==best[0]*r[1]:
  ties.append(k)
  if (abs(k),k)<(abs(best[2]),best[2]):best=r
assert best[2]==-504 and ties==[-504]
w,d,k,n,h,s=best;mu=F(h,4*n);v=F(s,16*n)-mu*mu;beta=F(-111,10);width=F(w,d);L=mu-width
assert width==v/(beta-mu)
S=10**12
def floor(x):x*=S;return x.numerator//x.denominator
lo,hi=floor(L),-floor(-mu)
gl,gu=-10691606481268-hi,-10691606481267-lo
assert (lo,hi,gl,gu,gu-gl)==(-11388397354191,-11388397323461,696790842193,696790872924,30731)
print('grid valid',valid,'winner',k,'ties',ties,'exact mean',mu,'variance',v,'width',width,'L',L,'ground ticks',lo,hi,'class gap ticks',gl,gu,'class width ticks',gu-gl)
# binary32: exact rational midpoint bounds for rounded ground -11.388397216796875.
f=F('-11.388397216796875');spacing=F(1,2**20)
assert f-spacing/2<F(lo,S)<=F(hi,S)<f+spacing/2
assert f/spacing==int(f/spacing)
print('ground unique binary32',f,'rounding cell',f-spacing/2,f+spacing/2)
# Exact midpoint test in class gap using floor dyadic lattice at exponent -1.
sp=F(1,2**24);x=F(gl,S)/sp;idx=x.numerator//x.denominator
mid=(F(idx)+F(1,2))*sp
assert F(gl,S)<mid<F(gu,S)
print('class gap crosses binary32 midpoint',mid,'width cap PASS; unique rounding NONWIN')
