import numpy as np,sys,json
from scipy.sparse import coo_matrix
from itertools import combinations,product
from fractions import Fraction as F
from math import comb
def parity(a):
 return 1-2*(np.bitwise_count(a)&1).astype(np.int64)
def masks(n,k):return [sum(1<<j for j in c)for c in combinations(range(n),k)]
def sector(u,d):
 vals=[]
 for D in combinations(range(16),d):
  dm=sum(1<<i for i in D)
  for U in combinations([i for i in range(16)if not(dm>>i&1)],u):
   vals.append(sum(1<<i for i in U)|(dm<<16))
 a=np.array(sorted(vals),np.uint64);assert len(a)==comb(16,d)*comb(16-d,u);return a
def ops(a,acts):
 out=a.copy();sg=np.ones(len(a),np.int64)
 for i,create in acts:
  b=np.uint64(1<<i);assert np.all(((out&b)!=0)!=bool(create));sg*=parity(out&(b-1));out^=b
 return out,sg
E=[(4*x+y,4*xx+yy)for x,y in product(range(4),repeat=2)for xx,yy in [(x+1,y),(x,y+1)]if xx<4 and yy<4]
def terms(s,i,j):
 ui=(s>>i)&1;di=(s>>(16+i))&1;uj=(s>>j)&1;dj=(s>>(16+j))&1
 for mask,act in [((ui&dj)!=0,[(i,0),(16+i,1),(16+j,0),(j,1)]),((di&uj)!=0,[(16+i,0),(i,1),(j,0),(16+j,1)])]:
  ix=np.flatnonzero(mask);y,sg=ops(s[ix],act);dst=np.searchsorted(s,y);assert np.all(s[dst]==y)
  yield ix,ix,np.full(len(ix),-2,np.int64);yield ix,dst,2*sg
 for a,b in [(i,j),(j,i)]:
  for sp in [0,16]:
   ix=np.flatnonzero((((s>>a)&1)==0)&(((s>>(a+16))&1)==0)&(((s>>(b+sp))&1)!=0))
   y,sg=ops(s[ix],[(b+sp,0),(a+sp,1)]);dst=np.searchsorted(s,y);assert np.all(s[dst]==y)
   yield ix,dst,-10*sg
def mat(s):
 rows=[];cols=[];vals=[]
 for i,j in E:
  for src,dst,z in terms(s,i,j):rows.append(dst.astype(np.int32));cols.append(src.astype(np.int32));vals.append(z)
 H=coo_matrix((np.concatenate(vals),(np.concatenate(rows),np.concatenate(cols))),shape=(len(s),len(s)),dtype=np.int64).tocsr()
 assert (H-H.T).nnz==0 and np.max(np.asarray(abs(H).sum(axis=1)))<=240
 return H
def rnd(x,d):return (1 if x>=0 else -1)*((abs(x)+d//2)//d)
def rv(x,d):return np.sign(x)*((abs(x)+d//2)//d)
def site_to_spin(w):
 U=np.zeros(len(w),np.uint64);D=U.copy()
 for i in range(16):U|=((w>>(2*i))&1)<<i;D|=((w>>(2*i+1))&1)<<i
 sg=np.ones(len(w),np.int64)
 for i in range(16):
  idx=((D>>i)&1)!=0;sg[idx]*=parity(U[idx]>>(i+1))
 return U|(D<<16),sg
S=json.load(open(sys.argv[1]));R=json.load(open(sys.argv[2]))
w=np.array(sorted(sum(1<<(2*i)for i in U)|sum(1<<(2*i+1)for i in D)for U in combinations(range(8),4)for D in combinations(sorted(set(range(8))-set(U)),3)),np.uint64)
q0=np.zeros(comb(16,7)*comb(9,7),np.int64)
s=sector(7,7)
sw=((w&0x55555555)<<1)|((w&0xaaaaaaaa)>>1)
site=(w[:,None]|(sw[None,:]<<16)).ravel();ms,sg=site_to_spin(site)
idx=np.searchsorted(s,ms);assert np.all(s[idx]==ms) and len(set(idx))==len(idx)
q0[idx]=sg*np.array([rnd(a*b,10**10)for a in S['base']['q']for b in S['base']['q']],np.int64)
H=mat(s);assert H.nnz==6754176
fi=np.searchsorted(s,((s&65535)<<16)|(s>>16))
# In spin-major order F swaps blocks, sign (-1)^(7*7)=-1.
v=rv(q0+q0[fi],2);u=rv(H@v,138);assert np.array_equal(v,v[fi]) and np.array_equal(u,u[fi])
c=S['cheb']['coefficients'];acc=v.astype(object)*c[0]+u.astype(object)*c[1]
for z in c[2:]:
 assert int(np.max(abs(u)))*480+int(np.max(abs(v)))<2**62
 x=rv(2*(H@u),138)-v;assert np.array_equal(x,x[fi]);acc+=x.astype(object)*z;v,u=u,x
mx=max(map(abs,acc));scale=max(1,(mx+10**10-1)//10**10)
q=np.array([rnd(int(x),scale)for x in acc],np.int64);Z=sum(int(x)**2 for x in q);num=sum(int(x)*int(y)for x,y in zip(q,H@q))
assert scale==S['cheb']['scale'] and Z==int(S['cheb']['norm']) and num==int(S['cheb']['num']) and Z==int(R['tileZ'])
assert np.array_equal(q,q[fi]);Et=F(num,10*Z);assert Et==F(R['tileE'])
print('spin-major seed literal exact',Z,num,flush=True)
del H,acc,v,u,q0
# norm/energy and densities by exact residue tests with independent integer uniqueness.
ns=[]
q2=[int(z)**2 for z in q]
for i in range(16):
 ns.append(F(sum(z for z,M in zip(q2,s)if (int(M)>>i&1)or(int(M)>>(16+i)&1)),Z))
assert sum(ns)==14
def primes(n):
 a=[];p=999983
 from math import isqrt
 while len(a)<n:
  if all(p%k for k in range(2,isqrt(p)+1)):a.append(p)
  p-=2
 return a
P=primes(6)
G=[];HH=[]
for row in R['matrices']:
 d=row['d'];t=sector(7+d,7);assert len(t)>=row['dim']; marked=np.zeros(len(t),bool)
 sites=row['sites'];V=np.zeros((len(t),12),np.int64)
 for j,i in enumerate(sites):
  ids=np.flatnonzero((((s>>i)&1)==0)&(((s>>(16+i))&1)==0))if d==1 else np.flatnonzero(((s>>i)&1)!=0)
  x,sign=ops(s[ids],[(i,d==1)]);dest=np.searchsorted(t,x);assert np.all(t[dest]==x);V[dest,j]=q[ids]*sign;marked[dest]=True
 assert int(marked.sum())==row['dim']
 HV=np.zeros_like(V);assert int(np.max(abs(V)))*240<2**62
 for i,j in E:
  for a,b,z in terms(t,i,j):HV[b]+=V[a]*z[:,None]
 B=int(np.max(abs(V)))**2*len(t)*240;assert __import__('math').prod(P)>2*B
 gg=np.array(row['G'],dtype=object);gg=np.vectorize(int,otypes=[object])(gg);hh=np.array(row['H'],dtype=object);hh=np.vectorize(int,otypes=[object])(hh)
 assert max(abs(int(x))for x in list(gg.flat)+list(hh.flat))<=B
 for p in P:
  assert len(t)*(p-1)**2<2**62
  X=V%p;Y=HV%p
  assert np.array_equal((X.T@X)%p,np.array(gg%p,np.int64))
  assert np.array_equal((X.T@Y)%p,np.array(hh%p,np.int64))
 print('charge',d,len(t),'all 144 G/H each 6 primes PASS, bounds',B,flush=True)
 G.append(gg);HH.append(hh);del V,HV,X,Y,t
# Geometry via unordered all-pairs torus periodic graph.
def tile(i):x,y=divmod(i,8);return (x//4)*2+y//4,(x%4)*4+y%4
allE=[(i,j)for i,j in combinations(range(64),2)if sum(min(abs(a-b),8-abs(a-b))for a,b in zip(divmod(i,8),divmod(j,8)))==1]
pairs={};inside=0
for i,j in allE:
 a,k=tile(i);b,l=tile(j)
 if a==b:inside+=1;assert tuple(sorted((k,l)))in E
 else:
  if a>b:a,b,k,l=b,a,l,k
  pairs.setdefault((a,b),[]).append((k,l))
assert len(allE)==128 and inside==96 and len(pairs)==4 and all(len(x)==8 for x in pairs.values())
seed=4*Et-sum(ns[i]*ns[j]for pp in pairs.values()for i,j in pp)/10
assert seed==F(R['prior'])
si={v:i for i,v in enumerate(R['matrices'][0]['sites'])};K=F(0);I=F(0);ret=F(0)
for z in R['pairout']:
 p=tuple(z['pair']);a,b=p;d=z['d'];ee=pairs[p]
 assert sorted(ee)==sorted(map(tuple,z['edges']))
 # Explicit tensor contraction (direct two-edge sum in pair sectors).
 g=sum(G[d][si[i],si[k]]*G[1-d][si[j],si[l]]for i,j in ee for k,l in ee)
 h=sum(HH[d][si[i],si[k]]*G[1-d][si[j],si[l]]+G[d][si[i],si[k]]*HH[1-d][si[j],si[l]]for i,j in ee for k,l in ee)
 assert g==int(z['G']) and h==int(z['H']) and g>0
 weight=F(2*g,Z**2);K+=weight;I+=F(2*h,10*Z**2)+2*Et*weight
 affected={a:1 if d==0 else 3,b:3 if d==0 else 1}
 lower=F(0)
 for path,ee2 in pairs.items():
  if path==p:continue
  hit=set(path)&set(p)
  if not hit:lower+=sum(ns[i]*ns[j]for i,j in ee2)/10
  else:
   assert len(hit)==1;x=next(iter(hit));ix=path.index(x)
   # Bound occupation of exact seam set, not number of bond incidences if repeats.
   assert len({e[ix]for e in ee2})==8
   lower+=min(ns)*(8-affected[x])/10
 ret+=weight*lower
assert K==F(R['normK']) and I==F(R['internal']) and ret==F(R['retained'])
for name,c,J in [('oldU',F(R['oldcoef']),I),('U',F(R['coef']),I-ret)]:
 u=(seed+2*c*K+c*c*J)/(1+c*c*K);assert u==F(R[name]);print(name,float(u),flush=True)
assert F(R['U'])<=F(-39767945994486,10**12)
print('all128 literal bonds, 8 pair sectors, conservative retained terms PASS')
