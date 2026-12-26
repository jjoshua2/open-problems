from fractions import Fraction as F
from itertools import product,combinations
from math import factorial,ceil,comb
import numpy as np,json
X,Y=3,4;n=X*Y;P=list(product(range(X),range(Y)));root=[P.index((1,y))for y in (1,2)];d=1<<n
h=F('3.04438');q=h.denominator;hn=h.numerator
E=[(i,j)for i,j in combinations(range(n),2)if sum(abs(P[i][a]-P[j][a])for a in (0,1))==1];deg=[4-sum(i in e for e in E)for i in range(n)];assert len(E)==17 and sum(deg)==14
z=np.array([[1-2*(b>>i&1)for i in range(n)]for b in range(d)],dtype=np.int64)
diag=q*sum(z[:,i]*z[:,j]for i,j in E);W=z@np.array(deg);Z=z[:,root].sum(1);Wmax=sum(deg);Bint=q*len(E)+n*hn;B=F(Bint,q)
# group action F × Rx × Ry (exact integer orbit).
perms=[[P.index((X-1-x if rx else x,Y-1-y if ry else y))for x,y in P]for rx,ry in product([0,1],repeat=2)]
O=np.array([[sum((b>>i&1)<<pi for i,pi in enumerate(pr))^((d-1)if f else 0)for b in range(d)]for f,pr in product([0,1],perms)],dtype=int)
seen=set();orbits=[]
for b in range(d):
 if b in seen:continue
 orb=O[:,b];ss=set(orb.tolist());seen|=ss;orbits.append((b,orb))
assert len(seen)==d
def reps(char):
 ix=np.full(d,-1,dtype=int);sg=np.zeros(d,dtype=np.int64);R=[];sizes=[]
 ch=[(-1)**sum(a*b for a,b in zip(c,char))for c in product([0,1],repeat=3)]
 for b,orb in orbits:
  v={};ok=True
  for t,s in zip(orb,ch):
   if t in v and v[t]!=s:ok=False;break
   v[t]=s
  if not ok:continue
  assert v[b]==1
  i=len(R);R.append(b);sizes.append(len(v))
  for t,s in v.items():ix[t]=i;sg[t]=s
 return np.array(R),np.array(sizes),ix,sg
S=1<<41
bmax=F(100,177);v=bmax*B;eb=F(3)**ceil(v);M=1
while True:
 Rz=eb*v**(M+1)/factorial(M+1);Rq=bmax*Wmax*eb*v**M/factorial(M)
 if max(Rz,Rq)<F(1,10**16):break
 M+=1
assert Bint*(S+3*M+3)<2**63 and Wmax*(S+3*M+3)<2**63 and M*(S+3*M+3)<2**63
def block(rep):
 R,sz,ix,sg=rep;ii=[];vv=[]
 for k in range(n):
  t=R^(1<<k);ii.append(ix[t]);vv.append(hn*sg[t])
 assert np.all(np.abs(diag[R])+sum(abs(v)for v in vv)<=Bint)
 def left(A):
  out=diag[R,None]*A
  for i,v in zip(ii,vv):out+=v[:,None]*A[i,:]
  return out//Bint
 return left
def run():
 zz=[0]*(M+1);dd=[0]*(M+1);dim=0;met=[]
 for c in product([0,1],repeat=2):
  a,b=reps((0,*c)),reps((1,*c));R0,s0,ix0,sg0=a;R1,s1,ix1,sg1=b
  dim+=len(R0)+len(R1);met.append([list(c),len(R0),len(R1)])
  plus,minus=block(a),block(b)
  jj=ix0[R1];ww=W[R1]*sg0[R1];assert np.all(ww[jj<0]==0)
  # common reps map under odd root observable; any absent orbit has zero odd value.
  i0=np.where(ix1[R0]>=0)[0];i1=ix1[R0[i0]];rootw=Z[R0[i0]]
  assert np.all(s0[i0]==s1[i1]) and np.all(Z[R0[ix1[R0]<0]]==0)
  assert np.all(Z[R1[ix0[R1]<0]]==0)
  A=np.eye(len(R0),dtype=np.int64)*S;C=np.eye(len(R1),dtype=np.int64)*S;D=np.zeros((len(R1),len(R0)),dtype=np.int64)
  zz[0]+=int(np.trace(A))+int(np.trace(C))
  for k in range(1,M+1):
   A1=minus(D);P1=(ww[:,None]*A[jj,:])//Wmax
   D=((k-1)*A1+P1)//k
   A=plus(A);C=minus(C)
   assert np.max(np.abs(A))<=S+k and np.max(np.abs(C))<=S+k and np.max(np.abs(D))<=S+3*k
   zz[k]+=int(np.trace(A))+int(np.trace(C))
   # 2*tr rootavg D; rootavg denominator 2 => exact sum as below.
   dd[k]+=int(np.sum(rootw*D[i1,i0]))
  print('block',c,len(R0),len(R1),'degrees',M,flush=True)
 assert dim==d and zz[0]==d*S and dd[0]==0
 return zz,dd,met
def poly(zz,dd):
 z=[];w=[];ez=[];ew=[]
 for k,(a,b)in enumerate(zip(zz,dd)):
  fac=F(1,factorial(k))
  z.append(F(a,d*S)*fac);ez.append(F(k,S)*fac)
  w.append(F(b,d*S)*F(k*Wmax,B)*fac);ew.append(F(3*k,S)*F(k*Wmax,B)*fac)
 return z,w,ez,ew
def ev(p,x):
 y=F(0)
 for a in reversed(p):y=y*x+a
 return y
def interval(p,x):
 z,w,ez,ew=p;Z=ev(z,x);Q=ev(w,x);a=ev(ez,x)+Rz;b=ev(ew,x)+Rq;assert Z>a
 vals=[i/j for i in(Q-b,Q+b)for j in(Z-a,Z+a)]
 return min(vals),max(vals)
def bernstein(p,a,b):
 M=len(p)-1;c=[p[-1]]
 for cn in reversed(p[:-1]):
  out=[F(0)]*(len(c)+1)
  for i,v in enumerate(c):out[i]+=a*v;out[i+1]+=(b-a)*v
  out[0]+=cn;c=out
 return [sum(c[k]*F(comb(i,k),comb(M,k))for k in range(i+1))for i in range(M+1)]
def cover(p,t,c):
 z,w,ez,ew=p;x=B/t
 H=[c*(a-e)-(b+f)for a,b,e,f in zip(z,w,ez,ew)]
 H[0]-=c*Rz+Rq
 # fix tiny beta constant remainder, Z~1; all strictly positive.
 bb=bernstein(H,F(0),x)
 if min(bb)>0:return [str(min(bb))]
 return None
if __name__=='__main__':
 zz,dd,met=run();p=poly(zz,dd)
 data={'H':str(h),'scale':S,'Bint':Bint,'B':str(B),'M':M,'beta_max':str(bmax),'Rz':str(Rz),'Rq':str(Rq),'blocks':met,'partition_trace':zz,'cross_trace':dd,'points':[],'covers':[]}
 for t in map(F,['1.77','1.78','1.79','1.8','1.85','1.9',2,'2.5',3,4]):
  a,b=interval(p,B/t);print('point',t,float(a),float(b),flush=True)
  data['points'].append({'T':str(t),'q':[str(a),str(b)]})
 for t,val in [('1.77','0.999'),('1.78','0.999'),('1.79','0.995'),('1.8','0.990'),('1.85','0.970'),('1.9','0.940'),(2,'0.890'),('2.5','0.680'),(3,'0.530'),(4,'0.330')]:
  y=cover(p,F(t),F(val))
  print('cover',t,val,'PASS'if y else 'nonwin',flush=True)
  if y:data['covers'].append({'Tmin':str(F(t)),'qU':str(F(val)),'min_bernstein':y[0]})
 json.dump(data,open('rows.json','w'),sort_keys=True)
