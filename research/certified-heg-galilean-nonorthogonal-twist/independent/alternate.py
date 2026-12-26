import json,itertools,math,sys
from fractions import Fraction as F
from collections import Counter
from functools import lru_cache
S=10**110
def need(x,m):
 if not x:raise ValueError(m)
def floor(x):return x.numerator//x.denominator
def ceil(x):return -(-x.numerator//x.denominator)
def up(x):return F(ceil(x*S),S)
def lo(x):return F(floor(x*S),S)
def atan(x,n):
 s=sum((-1)**k*x**(2*k+1)/(2*k+1)for k in range(n));t=s+(-1)**n*x**(2*n+1)/(2*n+1);return min(s,t),max(s,t)
a,b=atan(F(1,5),64);c,d=atan(F(1,239),40);pl=16*a-4*d;ph=16*b-4*c
def root(d):
 Q=10**40;v=d*d*Q**3;l=0;h=1
 while h**3<=v:h*=2
 while h-l>1:
  m=(l+h)//2
  if m**3<=v:l=m
  else:h=m
 return F(l,Q),F(h,Q)
@lru_cache(None)
def expneg(x):
 need(x>=0,'exp domain');k=0
 while x>F(1,2):x/=2;k+=1
 a=b=F(1);tl=th=F(1)
 for n in range(1,90):
  tl=lo(tl*x/n);th=up(th*x/n);a+=tl;b+=th
 b+=up(th*x/90/(1-x/91))
 for i in range(k):a,b=lo(a*a),up(b*b)
 return lo(1/b),up(1/a)
B={'sc':[[1,0,0],[0,1,0],[0,0,1]],'bcc':[[-1,1,1],[1,-1,1],[1,1,-1]],'fcc':[[0,1,1],[1,0,1],[1,1,0]],'rect-3x3x2':[[3,0,0],[0,3,0],[0,0,2]]}
C={'sc':(1,[[1,0,0],[0,1,0],[0,0,1]]),'bcc':(2,[[0,1,1],[1,0,1],[1,1,0]]),'fcc':(2,[[-1,1,1],[1,-1,1],[1,1,-1]]),'rect-3x3x2':(6,[[2,0,0],[0,2,0],[0,0,3]])}
def tr(A):return list(map(list,zip(*A)))
def mul(A,B):return [[sum(a*b for a,b in zip(x,y))for y in tr(B)]for x in A]
def det(A):return sum((-1)**(i+j+k)*0 for i,j,k in [])+A[0][0]*(A[1][1]*A[2][2]-A[1][2]*A[2][1])-A[0][1]*(A[1][0]*A[2][2]-A[1][2]*A[2][0])+A[0][2]*(A[1][0]*A[2][1]-A[1][1]*A[2][0])
def vectors(A,inv,K):
 bounds=[ceil(K*sum(abs(x)for x in r))for r in inv]
 out=set()
 for m in itertools.product(*(range(-b,b+1)for b in bounds)):
  v=tuple(sum(a*b for a,b in zip(r,m))for r in A)
  if max(map(abs,v))<=K:out.add(v)
 for v in out:
  for j in range(3):need(tuple(-x if k==j else x for k,x in enumerate(v))in out,'reflection')
 return out
def hist(vs,zero):
 H=Counter();C=[Counter()for k in range(3)]
 for v in vs:
  if not zero and not any(v):continue
  n=sum(x*x for x in v);H[n]+=1
  for k,x in enumerate(v):C[k][n]+=x*x
 return H,C
def powers(x,n,upper):
 p=[F(1)];f=up if upper else lo
 for j in range(n):p.append(f(p[-1]*x))
 return p
def tails(x,K):
 n=K+1;v=up(x**(2*n+1));t=up(x**(n*n));need(v<1,'tail ratio')
 # alternate sum (n+j)^2 = n^2 +2nj+j(j-1)+j; positive geometric.
 A=up(t/(1-v));D=up(t*(n*n/(1-v)+(2*n+1)*v/(1-v)**2+2*v*v/(1-v)**3))
 Z=up(1+2*sum(up(x**(j*j))for j in range(1,n))+2*A);Q=up(2*sum(j*j*up(x**(j*j))for j in range(1,n))+2*D)
 return up(6*A*Z*Z),up(2*D*Z*Z+4*A*Q*Z)
def run(data,prior):
 old={(x['shape'],F(x['y'])):x for x in data['rows']};pp={F(x['y']):x for x in prior['unique_y']};res=[];primal=[];checks=0
 for shape,A in B.items():
  k,C0=C[shape];d=det(A);need(mul(tr(A),C0)==[[k*int(i==j)for j in range(3)]for i in range(3)],'dual metric')
  inv=[[F(x,k)for x in r]for r in tr(C0)];invC=[[F(x,k)for x in r]for r in tr(A)]
  vs=vectors(A,inv,12);H,M=hist(vs,False);n=min(H);dl,dh=root(d);short=next(x for x in data['shortest']if x['shape']==shape)
  need(d==short['det'] and n==short['shortest_int_sq'] and H[n]==short['multiplicity']and [p[n]for p in M]==short['coordinate_moments'],'shortest shell')
  need(n*pl*pl/dh>3,'continuous y')
  for y in map(F,['.1','.2','1/3','.5','.75','1','1.5','2','3','4','8']):
   x=expneg(pl*pl*y/dh)[1];pw=powers(x,max(H),True);R,Q=tails(x,12);R=up(R+sum(H[q]*pw[q]for q in H));Mhi=[up((Q+sum(m[q]*pw[q]for q in H))/dl)for m in M]
   r=old[shape,y];need(R<=F(r['R']),'R upper direction')
   if R>=1:
    need(r['cap'] is None,'denom nonwin');res.append([shape,str(y),None,None]);continue
   cap=up(2*ph*ph*y*max(Mhi)/(1-R));flux=up(2*R/(1-R*R));need(r['cap'] is not None and cap<=F(r['cap'])and flux<=F(r['flux_cap']),'directed cap')
   need(all(a<=F(b)for a,b in zip(Mhi,r['coord_upper'])),'moment direction')
   res.append([shape,str(y),str(cap),str(flux)]);checks+=1
  ps=vectors(C0,invC,18);HH,MM=hist(ps,True);al,ah=dl/(k*k),dh/(k*k)
  for y in map(F,['.5','1','2']):
   xl=expneg(ah/y)[0];xh=expneg(al/y)[1];LP=powers(xl,max(HH),False);HP=powers(xh,max(HH),True);T,U=tails(xh,18);zl=sum(HH[q]*LP[q]for q in HH);zh=up(T+sum(HH[q]*HP[q]for q in HH));iv=[]
   cap=F(old[shape,y]['cap']);r=next(x for x in data['primal_controls']if x['shape']==shape and F(x['y'])==y)
   for i,m in enumerate(MM):
    l=lo(1-2*ah/y*(U+sum(m[q]*HP[q]for q in HH))/zl);h=up(1-2*al/y*sum(m[q]*LP[q]for q in HH)/zh)
    need(-cap<=l<=h<=cap,'primal cap');need(F(r['bounds'][i][0])<=l<=h<=F(r['bounds'][i][1]),'author primal enclosure');iv.append([str(l),str(h)])
   primal.append([shape,str(y),iv])
 # Independently recompute comparisons on frozen author exact cap (not independent tightened values)
 cc=[]
 for (g,y),r in old.items():
  if g=='sc'or r['cap'] is None:continue
  s=old['sc',y];q={'shape':g,'y':str(y),'curvature_vs_sc_tensor':F(r['cap'])<F(s['cap']),'flux_vs_sc_allvector':F(r['flux_cap'])<F(s['flux_cap'])}
  if y in pp and pp[y]['cap']is not None:q['curvature_vs_prior_sc_axis']=F(r['cap'])<F(pp[y]['cap'])
  cc.append(q)
 need(cc==data['comparisons'],'comparison rows')
 return dict(rows=res,primal=primal,checks=checks,comparisons=len(cc),tensor=sum(r['curvature_vs_sc_tensor']for r in cc),flux=sum(r['flux_vs_sc_allvector']for r in cc),prior_axis=sum(r.get('curvature_vs_prior_sc_axis',False)for r in cc))
if __name__=='__main__':
 z=run(json.load(open(sys.argv[1])),json.load(open(sys.argv[2])));print(json.dumps(z))
