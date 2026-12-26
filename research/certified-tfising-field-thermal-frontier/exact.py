from fractions import Fraction as F
from itertools import product,combinations
from math import factorial,ceil,comb
import numpy as np,json,sys
# scipy only proposes positive Perron vector; frozen witness replay uses --frozen with no solver call
h=F(sys.argv[1]);Tmin=F(sys.argv[2]);tag=str(h).replace('/','_');q=h.denominator;hn=h.numerator
X,Y=3,4;n=X*Y;P=list(product(range(X),range(Y)));root=[P.index((1,y))for y in (1,2)];d=1<<n
E=[(i,j)for i,j in combinations(range(n),2)if sum(abs(P[i][a]-P[j][a])for a in (0,1))==1];deg=[4-sum(i in e for e in E)for i in range(n)];assert len(E)==17 and sum(deg)==14
z=np.array([[1-2*(b>>i&1)for i in range(n)]for b in range(d)],dtype=np.int64)
# shift A=-H+17 I, entrywise nonnegative in full Z basis.
diag=q*(len(E)+sum(z[:,i]*z[:,j]for i,j in E));W=z@np.array(deg);Z=z[:,root].sum(1);Wmax=sum(deg);Babs=2*q*len(E)+n*hn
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
allrep={c:reps(c)for c in product([0,1],repeat=3)};dmax=max(len(r[0])for r in allrep.values())
assert sum(len(r[0])for r in allrep.values())==d
def rows(rep):
 R,sz,ix,sg=rep;ii=[];vv=[]
 for k in range(n):
  t=R^(1<<k);ii.append(ix[t]);vv.append(hn*sg[t])
 assert np.all(np.abs(diag[R])+sum(abs(v)for v in vv)<=Babs)
 return ii,vv
def positive_bound():
 rep=allrep[0,0,0];R,sz,ix,sg=rep;ii,vv=rows(rep);assert np.all(sg==1)
 if '--frozen' in sys.argv:p=json.load(open('witness_'+tag+'.json'))['p']
 else:
  from scipy.sparse.linalg import eigsh
  from scipy.sparse import coo_matrix
  rr=[];cc=[];aa=[]
  for i in range(len(R)):
   rr.append(i);cc.append(i);aa.append(float(diag[R[i]]))
   for t,v in zip(ii,vv):
    j=t[i];rr.append(i);cc.append(j);aa.append(float(v[i])*np.sqrt(sz[i]/sz[j]))
  A=coo_matrix((aa,(rr,cc)),shape=(len(R),len(R))).tocsr()
  _,u=eigsh(A,k=1,which='LA',v0=np.ones(len(R)),tol=1e-11)
  x=np.abs(u[:,0])/np.sqrt(sz);x/=max(x);p=list(map(int,np.round(x*10**12)))
 assert len(p)==len(R)and min(p)>0
 # Exact Collatz bound, extends to all literal full orbit states by symmetry.
 y=[int(diag[R[i]])*p[i]+sum(int(v[i])*p[t[i]]for t,v in zip(ii,vv))for i in range(len(R))]
 b=max(F(v,u)for u,v in zip(p,y));Bint=ceil(b);assert Bint<=Babs
 json.dump({'p':p,'collatz_upper':str(b),'Bint':Bint},open('witness_'+tag+'.json','w'),sort_keys=True)
 return Bint,b
Bint,bound=positive_bound();B=F(Bint,q)
# physical orthonormal similarity row normalization sqrt orbit sizes1..8. Exact A_phys/B contraction by PF bound.
S=1<<max(k for k in range(64)if Babs*4*(1<<k)<2**63)
eps=F(3*dmax,S);bmax=1/Tmin;v=bmax*B;eb=F(3)**ceil(v);M=1
while True:
 Rz=eb*v**(M+1)/factorial(M+1);Rq=bmax*Wmax*eb*v**M/factorial(M)
 if max(Rz,Rq)<F(1,10**16):break
 M+=1
assert 3*F(3*M+1,2)*eps<1 and 8*S<2**63 and Babs*4*S<2**63 and Wmax*4*S<2**63
def block(rep):
 R,sz,ix,sg=rep;ii,vv=rows(rep)
 def left(A):
  out=diag[R,None]*A
  for i,v in zip(ii,vv):out+=v[:,None]*A[i,:]
  return out//Bint
 return left
def run():
 zz=[0]*(M+1);dd=[0]*(M+1);dim=0;met=[]
 for c in product([0,1],repeat=2):
  a,b=allrep[0,*c],allrep[1,*c];R0,s0,ix0,sg0=a;R1,s1,ix1,sg1=b;dim+=len(R0)+len(R1);met.append([list(c),len(R0),len(R1)])
  plus,minus=block(a),block(b)
  jj=ix0[R1];ww=W[R1]*sg0[R1];assert np.all(ww[jj<0]==0)
  i0=np.where(ix1[R0]>=0)[0];i1=ix1[R0[i0]];rootw=Z[R0[i0]]
  assert np.all(s0[i0]==s1[i1]) and np.all(Z[R0[ix1[R0]<0]]==0) and np.all(Z[R1[ix0[R1]<0]]==0)
  A=np.eye(len(R0),dtype=np.int64)*S;C=np.eye(len(R1),dtype=np.int64)*S;D=np.zeros((len(R1),len(R0)),dtype=np.int64)
  zz[0]+=sum(map(int,np.diag(A)))+sum(map(int,np.diag(C)))
  for k in range(1,M+1):
   A1=minus(D);P1=(ww[:,None]*A[jj,:])//Wmax;D=A1+(P1-A1)//k
   A=plus(A);C=minus(C)
   assert np.max(np.abs(A))<4*S and np.max(np.abs(C))<4*S and np.max(np.abs(D))<4*S
   zz[k]+=sum(map(int,np.diag(A)))+sum(map(int,np.diag(C)));dd[k]+=sum(map(int,rootw*D[i1,i0]))
  print('block',h,Tmin,c,len(R0),len(R1),'degrees',M,flush=True)
 assert dim==d and zz[0]==d*S and dd[0]==0
 return zz,dd,met
def poly(zz,dd):
 z=[];w=[];ez=[];ew=[]
 for k,(a,b)in enumerate(zip(zz,dd)):
  fac=F(1,factorial(k))
  z.append(F(a,d*S)*fac);ez.append(k*eps*fac)
  w.append(F(b,d*S)*F(k*Wmax,B)*fac);ew.append(F(3*k+1,2)*eps*F(k*Wmax,B)*fac if k else F(0))
 return z,w,ez,ew
def ev(p,x):
 y=F(0)
 for a in reversed(p):y=y*x+a
 return y
def interval(p,t):
 x=B/t;z,w,ez,ew=p;Z=ev(z,x);Q=ev(w,x);ee=F(3)**ceil(x);rz=ee*x**(M+1)/factorial(M+1);rq=Wmax/t*ee*x**M/factorial(M)
 a=ev(ez,x)+rz;b=ev(ew,x)+rq
 if Z<=a:return None
 vals=[i/j for i in(Q-b,Q+b)for j in(Z-a,Z+a)]
 return min(vals),max(vals)
def cover(p,t,c):
 z,w,ez,ew=p;x=B/t
 H=[c*(a-e)-(b+f)for a,b,e,f in zip(z,w,ez,ew)]
 H[0]-=c*Rz+Rq
 # Lower Bernstein via exact integer grid, works for large degree without huge lcm.
 G=1<<100;v=[(a*x**k*G).__floor__()for k,a in enumerate(H)]
 den=[comb(M,k)for k in range(M+1)];minval=None
 for i in range(M+1):
  C=1;val=0
  for k in range(i+1):
   val+=v[k]*C//den[k]
   if k<i:C=C*(i-k)//(k+1)
  minval=val if minval is None else min(minval,val)
 if minval>0:return str(F(minval,G))
 return None
if __name__=='__main__':
 print('setup',h,Tmin,'B',B,'S',S,'M',M,'eps',eps,flush=True)
 zz,dd,met=run();p=poly(zz,dd);data={'h':str(h),'Tmin':str(Tmin),'scale':S,'Bint':Bint,'Babs':Babs,'B':str(B),'collatz':str(bound),'dmax':dmax,'eps':str(eps),'M':M,'Rz':str(Rz),'Rq':str(Rq),'blocks':met,'partition_trace':zz,'cross_trace':dd,'points':[],'covers':[]}
 for t in sorted(set([Tmin,F('1.8'),F('1.83'),F('1.84'),F('1.85'),F(2),F('2.27'),F('1.77'),F(1),F('.5'),F('.3')])):
  if t<Tmin and t not in [F('1.8'),F('1.83'),F('1.77')]:continue
  iv=interval(p,t)
  if iv is None:print('point nonwin precision',t,flush=True);continue
  a,b=iv;print('point',t,float(a),float(b),flush=True);data['points'].append({'T':str(t),'q':[str(a),str(b)]})
 for t in sorted(set([Tmin,F(1),F('1.5'),F('1.84'),F('1.85'),F(2),F('2.27'),F(3),F(4)])):
  if t<Tmin:continue
  iv=interval(p,t)
  if iv is None or iv[1]>=1:print('cover nonwin point',t,flush=True);continue
  c=min(F(999,1000),F(ceil(iv[1]*1000)+2,1000))
  if c<=iv[1]:continue
  z=cover(p,t,c)
  if not z and c<F(999,1000):c=F(999,1000);z=cover(p,t,c)
  print('cover',t,c,'PASS'if z else 'nonwin',flush=True)
  if z:data['covers'].append({'Tmin':str(t),'qU':str(c),'min_bernstein_L':z})
 json.dump(data,open('rows_'+tag+'.json','w'),sort_keys=True)
