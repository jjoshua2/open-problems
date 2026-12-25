from fractions import Fraction as F
from math import floor,ceil,isqrt,lcm
from bisect import bisect_left,bisect_right
from functools import lru_cache
from pathlib import Path
import json,sys
P=Path(sys.argv[1]);S=10**28;M=131072
def iv(x):
 z=F(x)*S;return floor(z),ceil(z)
def add(a,b):return a[0]+b[0],a[1]+b[1]
def neg(a):return -a[1],-a[0]
def sub(a,b):return add(a,neg(b))
def mul(a,b):
 z=[x*y for x in a for y in b];return min(z)//S,-(-max(z)//S)
def div(a,b):
 assert b[0]>0;z=[F(x*S,y)for x in a for y in b];return floor(min(z)),ceil(max(z))
def sqrtb(a):
 x=isqrt(a[0]*S);y=isqrt(a[1]*S);return x,y+(y*y<a[1]*S)
def at(q,N):
 a=sum(F((-1)**j,(2*j+1)*q**(2*j+1))for j in range(N));b=a+F((-1)**N,(2*N+1)*q**(2*N+1));return floor(min(a,b)*S),ceil(max(a,b)*S)
PI=sub(mul(iv(16),at(5,50)),mul(iv(4),at(239,24)))
def trig(x,s):
 term=x if s else iv(1);v=term;xx=mul(x,x)
 for j in range(1,30):
  term=neg(div(mul(term,xx),iv((2*j)*(2*j+1)if s else (2*j)*(2*j-1))));v=add(v,term)
 nxt=neg(div(mul(term,xx),iv(60*61 if s else 59*60)));err=max(abs(a)for a in nxt);return v[0]-err,v[1]+err
h=div(PI,iv(M));C=[iv(1)];Sine=[iv(0)];c=trig(h,False);s=trig(h,True)
for j in range(M):
 C.append(sub(mul(C[j],c),mul(Sine[j],s)));Sine.append(add(mul(Sine[j],c),mul(C[j],s)))
lo=[max(-2*S,-2*x[1])for x in C];hi=[min(2*S,-2*x[0])for x in C]
for j in range(1,M+1):lo[j]=max(lo[j],lo[j-1])
for j in range(M-1,-1,-1):hi[j]=min(hi[j],hi[j+1])
assert all(a<=b for a,b in zip(lo,hi))
# independent exact mean via sin endpoint difference, not midpoint sinc.
means=[mul(iv(-2),div(sub(Sine[j+1],Sine[j]),h))for j in range(M)]
pl=[0];ph=[0];cl=[0]
for j,(a,b)in enumerate(means):pl.append(pl[-1]+a);ph.append(ph[-1]+b);cl.append(cl[-1]+lo[j])
@lru_cache(None)
def band(mu):
 zl,zh=iv(mu);full=poss=lower=upper=0
 for i in range(M):
  a=max(0,min(M,bisect_left(hi,zl-hi[i+1])-1));b=min(M,bisect_left(lo,zh-lo[i]));assert 0<=a<=b<=M
  full+=a;poss+=b;lower+=a*(means[i][0]-zh)+pl[a];upper+=a*(means[i][1]-zl)+ph[a]
  # all potentially occupied lower corners in j[a,b) are strictly below upper cutoff.
  lower+=(b-a)*(lo[i]-zh)+cl[b]-cl[a]
 return F(full,M*M),F(poss,M*M),F(lower,M*M*S),F(upper,M*M*S)
print('independent endpoint-sine grid',M,'max enclosure width',float(F(max(b-a for a,b in zip(lo,hi)),S)),flush=True)
# Direct CAR 16 basis with hole B and particle A modes, each spin. In sorted Fock order (B_up,A_up,B_down,A_down) the anomalous term has minus sign as expected; eigenvalues invariant under local |AB> sign gauge.
def act(bits,k,create):
 if bool((bits>>k)&1)==create:return None
 return bits^(1<<k),(-1 if (bits&((1<<k)-1)).bit_count()&1 else 1)
def pairn(p,z,s):
 b,a=2*s,2*s+1;N=[[F(0)]*16 for _ in range(16)]
 for i in range(16):
  N[i][i]=(1-p)*((i>>a)&1)+p*(1-((i>>b)&1))
  for seq in (((b,True),(a,True)),((a,False),(b,False))):
   j=i;w=1
   for k,c in seq:
    y=act(j,k,c)
    if y is None:break
    j,v=y;w*=v
   else:N[j][i]+=w*z
 assert N==list(map(list,zip(*N)));return N
def pd(A):
 # Independent symmetric fraction-free leading minors via Bareiss, exact integer scaling.
 d=lcm(*(v.denominator for row in A for v in row));a=[[int(v*d)for v in row]for row in A];prev=1;piv=[]
 for k in range(len(a)):
  b=a[k][k];assert b>0;piv.append(b)
  for i in range(k+1,len(a)):
   for j in range(i,len(a)):
    z=b*a[i][j]-a[i][k]*a[j][k];assert z%prev==0;a[i][j]=a[j][i]=z//prev
  prev=b
 return len(piv)
def local(row,U,low,high):
 p,z,L=map(F,[row['p_center'],row['z_center'],row['L_center']]);pa,pb,g=map(F,[row['pa'],row['pb'],row['gamma']]);assert low<=p<=high<=F(1,2)and pa>=pb>=0
 Nu=pairn(p,z,0);Nd=pairn(p,z,1);D=[[sum(Nu[i][k]*Nd[k][j]for k in range(16))for j in range(16)]for i in range(16)]
 assert D==list(map(list,zip(*D)))
 A=[[U*D[i][j]+g*(Nu[i][j]+Nd[i][j]) for j in range(16)]for i in range(16)]
 for i in range(16):A[i][i]+=pa*(1-p)*(((i>>1)&1)+((i>>3)&1))+pb*p*((i&1)+((i>>2)&1))-L
 assert pd(A)==16
 dp=max(p-low,high-p);z0l,z0h=sqrtb(iv(p*(1-p)));zl=sqrtb(iv(low*(1-low)))[0];zh=sqrtb(iv(high*(1-high)))[1]
 e0=max(z-F(z0l,S),F(z0h,S)-z);dz=max(z-F(zl,S),F(zh,S)-z)
 safe=L-(U*(2+e0)+2*abs(g))*(dp+dz)-2*(pa+pb)*dp
 return safe
for r in json.load(open(P/'certified.json')):
 n,U,mu,pa,pb,g=map(F,[r[k]for k in ('n','U','mu','pa','pb','gamma')]);p,q,Il,Ih=band(mu);assert p>=F(r['p_lower'])and q<=F(r['p_upper'])
 # check even if independent grid tighter, certify midpoint from recorded interval
 L=local(r,U,min(p,F(r['p_center'])),max(q,F(r['p_center'])))
 JL=band(mu-pb)[2];KL=band(mu+pa)[2]
 E=(mu-g)*n+2*(JL+KL-Ih+(pa-pb)*p)+L
 assert E>=F(r['lower'])>F(r['old']);print('INDEPENDENT EXACT ENERGY PASS',n,U,'floor',r['lower'],'reserve',float(E-F(r['lower'])),flush=True)
D={r['id']:r for r in json.load(open(P/'derived.json'))}
for r in json.load(open(P/'defect_certified.json')):
 n,U,mu,pa,pb,g,dmax=map(F,[r[k]for k in ('n','U','mu','pa','pb','gamma','D_upper')]);assert dmax==F(D[r['id']]['D_upper'])
 if n==1:assert mu==0;p=q=F(1,2)
 else:p,q,_,_=band(mu)
 assert p>=F(r['p_lower'])and q<=F(r['p_upper'])
 L=local(r,F(1),min(p,F(r['p_center'])),max(q,F(r['p_center'])))
 r0=(2*(L-g*n-dmax)-(pa-pb)*(n-2*p))/(pa+pb);rtrue=r0-2*max(abs(p-n/2),abs(q-n/2))
 assert rtrue>=F(r['r_true_lower'])>0;print('INDEPENDENT EXACT DEFECT PASS',r['id'],r['r_true_lower'],'reserve',float(rtrue-F(r['r_true_lower'])),flush=True)
