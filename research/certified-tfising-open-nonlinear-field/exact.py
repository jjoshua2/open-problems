from fractions import Fraction as F
from itertools import product
from math import factorial,ceil,isqrt
import numpy as np,json
pts=list(product(range(2),range(3)));n=6;d=64
E=[(i,j)for i in range(n)for j in range(i+1,n)if sum(abs(pts[i][a]-pts[j][a])for a in (0,1))==1]
assert len(E)==7
z=np.array([[1-2*(t>>i&1)for i in range(n)]for t in range(d)],dtype=object)
flips=[np.array([t^(1<<i)for t in range(d)])for i in range(n)]
js=[pts.index((0,0)),pts.index((0,1))]
def little(h,T,b,star=None):
 if star is None: nn,ddim,e,zmat,fl,obs=n,d,E,z,flips,js
 else:
  nn=1+star;ddim=1<<nn;e=[(0,i)for i in range(1,nn)]
  zmat=np.array([[1-2*(t>>i&1)for i in range(nn)]for t in range(ddim)],dtype=object)
  fl=[np.array([t^(1<<i)for t in range(ddim)])for i in range(nn)];obs=[0]
 n0,d0=nn,ddim
 from math import lcm
 q=lcm(h.denominator,b.denominator);hn=int(h*q);bn=int(b*q)
 diag=q*sum(zmat[:,i]*zmat[:,j]for i,j in e)+bn*zmat.sum(1)
 def left(A):
  out=diag[:,None]*A
  for idx in fl:out+=hn*A[idx,:]
  return out
 beta=1/T;B=F(len(e))+h*n0+b*n0;v=beta*B;eb=F(3)**ceil(v)
 M=1
 while True:
  R=eb*v**(M+1)/factorial(M+1)
  if R<F(1,10**18):break
  M+=1
 x=beta/q;a,c=x.numerator,x.denominator;den=c**M*factorial(M)*d0
 w=[a**k*c**(M-k)*(factorial(M)//factorial(k))for k in range(M+1)]
 A=np.eye(d0,dtype=object);Z=w[0]*d0;m=[0]*len(obs)
 for k in range(1,M+1):
  A=left(A);dd=np.diag(A);Z+=w[k]*sum(dd)
  for t,j in enumerate(obs):m[t]+=w[k]*sum(dd*zmat[:,j])
 Z=F(int(Z),den);assert Z>R
 ans=[]
 for val in m:
  v=F(int(val),den);r=[a/b for a in(v-R,v+R)for b in(Z-R,Z+R)]
  ans.append((max(F(0),min(r)),min(F(1),max(r))))
 return ans,{'M':M,'B':str(B),'R':str(R),'Z':str(Z),'m_numerators':[str(F(int(val),den))for val in m]}
def sqrt_bounds(x,k=10**22):
 a=isqrt(x.numerator*k*k//x.denominator)
 l,u=F(a,k),F(a+1,k);assert l*l<=x<=u*u
 return l,u
def exp_upper(x):
 assert x>=0
 n=max(20,ceil(x)*3)
 while True:
  term=x**(n+1)/factorial(n+1)/(1-x/F(n+2));assert term>0
  if term<F(1,10**18):break
  n+=20
 return sum(x**k/F(factorial(k)) for k in range(n+1))+term
def oneup(h,T,b,degree):
 B=b+degree;l,u=sqrt_bounds(h*h+B*B)
 ep=exp_upper(2*u/T);return min(F(1),B/l*(ep-1)/(ep+1))
def fl(x):return str(F(x.numerator*10**12//x.denominator,10**12))
def ce(x):return str(F(-(-x.numerator*10**12//x.denominator),10**12))
def allowed_sites(L):
 ans={}
 for x,name in [((0,0),'corner'),((0,L//2),'edge'),((L//2,L//2),'center')]:
  al=set();count=0
  for swap,sx,sy,j in product([0,1],[-1,1],[-1,1],range(n)):
   def off(p):a,b=p;return (sx*(b if swap else a),sy*(a if swap else b))
   a,b=off(pts[j]);p=[(x[0]+off(k)[0]-a,x[1]+off(k)[1]-b)for k in pts]
   if any(not(0<=u<L and 0<=v<L)for u,v in p):continue
   assert len(set(p))==6 and p[j]==x
   assert {(i,k)for i in range(6)for k in range(i+1,6)if sum(abs(p[i][a]-p[k][a])for a in (0,1))==1}==set(E)
   al.add(pts[j][1]==1);count+=1
  assert al and (name!='corner' or al=={False}) and (name=='corner' or True in al)
  deg=sum(0<=x[0]+a<L and 0<=x[1]+b<L for a,b in[(0,1),(0,-1),(1,0),(-1,0)])
  assert deg=={'corner':2,'edge':3,'center':4}[name]
  leaves=[(x[0]+a,x[1]+b)for a,b in[(0,1),(0,-1),(1,0),(-1,0)]if 0<=x[0]+a<L and 0<=x[1]+b<L]
  assert len(set(leaves))==deg and all(sum(abs(a[k]-b[k])for k in (0,1))==2 for i,a in enumerate(leaves)for b in leaves[i+1:])
  ans[name]={'local_types':sorted(al),'degree':deg,'embeddings':count}
 return ans
if __name__=='__main__':
 rows=[];local=[];con=[];geom={L:allowed_sites(L)for L in [11,21]}
 for h,T,b in product(map(F,[2,3,'3.5',4]),map(F,[1,2,4]),map(F,[1,2,4])):
  m,info=little(h,T,b);stars={k:little(h,T,b,k)for k in [2,3,4]};local.append({'h':str(h),'T':str(T),'b':str(b),'intervals':[[str(x)for x in q]for q in m],'stars':{k:{'intervals':[[str(x)for x in y]for y in v[0]],**v[1]}for k,v in stars.items()},**info})
  for L,gg in geom.items():
   vals={}
   for name,g in gg.items():
    low=max(max(m[int(k)][0]for k in g['local_types']),stars[g['degree']][0][0][0]);up=oneup(h,T,b,g['degree']);assert low<=up
    vals[name]=[fl(low),ce(up)]
   rows.append({'L':L,'h':str(h),'T':str(T),'b':str(b),'m':vals})
   for a,z0 in [('edge','corner'),('center','corner'),('center','edge')]:
    gap=F(vals[a][0])-F(vals[z0][1]);con.append({'L':L,'h':str(h),'T':str(T),'b':str(b),'a':a,'bsite':z0,'gap':str(gap),'strict':gap>0})
  print(h,T,b,m[1][0]>oneup(h,T,b,2),flush=True)
 json.dump({'local':local,'geometry':geom,'rows':rows,'comparisons':con},open('rows.json','w'),sort_keys=True)
 print('summary',len(rows),len(con),sum(r['strict']for r in con))
