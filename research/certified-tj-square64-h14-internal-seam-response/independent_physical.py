import sys,json
M,R,P=(json.load(open(x)) for x in sys.argv[1:4])

from fractions import Fraction as F
import itertools,json,math
def quad(m,q):return sum(int(x)*a*b for r,a in zip(m,q) for x,b in zip(r,q))
def det(m):
 a=[list(map(F,r))for r in m];d=F(1)
 for i in range(len(a)):
  p=a[i][i];assert p>0;d*=p
  for j in range(i+1,len(a)):
   for k in range(i+1,len(a)):a[j][k]-=a[j][i]*a[i][k]/p
 return d
for z in M:assert det(z['G'])>0
M4=[M[0]]*3+[M[1]]
actual={tuple(sorted((8*y+x,8*((y+dy)%8)+(x+dx)%8)))for y in range(8)for x in range(8)for dx,dy in [(1,0),(0,1)]}
assert len(actual)==128
mapping={8*(y+2*b)+x:(b,i) for b,z in enumerate(M4)for i,(x,y) in enumerate(z['pos'])}
assert len(mapping)==64
internal=[set()for _ in range(4)];ext=[]
for a,b in actual:
 i,p=mapping[a];j,q=mapping[b]
 if i==j:internal[i].add(tuple(sorted((p,q))))
 else:ext.append((i,p,j,q))
assert len(ext)==32
for z,i in zip(M4,internal):assert i==set(map(tuple,z['E']))
assert sum(16-z['h1']-z['h2'] for z in M4)==50
for row in R:
 coeff=row['coef'];norm=[quad(z['G'],q)for z,q in zip(M4,coeff)]
 rho=[[F(quad(D,q),n)for D in z['D']]for z,q,n in zip(M4,coeff,norm)]
 en=sum(F(quad(z['H'],q),10*n)for z,q,n in zip(M4,coeff,norm))-sum(rho[i][a]*rho[j][b]for i,a,j,b in ext)/20
 assert en==F(row['E']) and norm==list(map(int,row['norm']))
 assert rho==[list(map(F,v))for v in row['density']]
 assert all(sum(d)==16-z['h1']-z['h2'] for d,z in zip(rho,M4))
 A=(en+F(657,10))/F(19,10);assert A==F(row['A'])
 print(row['kind'],float(en),float(A))
A=F(R[-1]['A']);assert A<15;assert F(R[-1]['E'])<=F(-37297982786649,10**12)
def opt(vals):
 # derive upper concave envelope of integer occupations using support lines (dual), lambda>=0
 cand=[F(0)]
 for a,b in itertools.combinations(range(len(vals)),2):
  slope=(vals[b]-vals[a])/(b-a)
  if slope>=0:cand.append(slope)
 return min(A*s+max(v-s*a for a,v in enumerate(vals)) for s in cand)
def vals(k):
 N=64;h=14;n=N-h;M=128;ans=[[]for _ in range(7)]
 for a in range(21):
  bo=4*h-2*a;bh=2*a
  def sq(n,t):
   q,r=divmod(t,n);return n*q*q+r*(2*q+1)
  po=sq(n,bo);ph=sq(h,bh)
  f=F(5*n+9*bo-2*po+8*bh-2*ph,4)
  off=F(10*bo-2*po+8*bh-2*ph,4)
  r=a*(M-4*h+9+a)-ph
  w=5*n*(a+1)+(9-a)*bo-2*po;wo=5*n*a+(10-a)*bo-2*po
  cre=F(r,M) if k==1 else F(a)
  for arr,v in zip(ans,[a+F(k,M)*(f-a),a+F(k,M)*(off-a),cre+F(k,M)*(f-a),cre+F(k,M)*(off-a),F(k*w,4*M),F(k*wo,4*M),F(5*n-bo,4)]):arr.append(v)
 caps=list(map(opt,ans));return min(caps[i]for i in [0,2,4,6]),min(caps[i]for i in [1,3,5])
K={k:vals(k)for k in [1,2,4,8,16]}
assert {str(k):list(map(str,v))for k,v in K.items()}==P['K']
for r in [1,2,4,8]:
 v=dict(single=min(K[1][0],K[r][0]/r),trace=min(K[2][0],K[2*r][0]/r),offsingle=min(K[1][1],K[r][1]/r),offtrace=min(K[2][1],K[2*r][1]/r))
 assert {k:str(a)for k,a in v.items()}==P['orbit'][str(r)]
assert str(min(K[1][0],K[2][0]/2))==P['pi_single'];print('all Ky Fan via independent exact dual PASS')
