import numpy as np,json,hashlib,math,sys,itertools,resource
from pathlib import Path
from fractions import Fraction as F
P=Path(sys.argv[1]);w=json.loads(sys.argv[2]);base=P/sys.argv[3];assert hashlib.sha256(base.read_bytes()).hexdigest()==w['base_sha']
f=np.load(base,allow_pickle=False);v=f['v'].astype(np.int64);C=f['c'].astype(np.int64);dim=int(f['dim']);K=v.shape[1];J=list(map(int,f['j']));sg=list(map(int,f['sgn']));M=list(map(int,f['M']));assert int(f['parity'])==1
if dim==2:
 assert K==32 and np.max(abs(C))**2*C.size<2**63
 score=[0]*K
 for i in range(4):
  sc=np.sum(np.moveaxis(C,i,0).reshape(K,-1)**2,axis=1,dtype=np.int64)
  for j,z in enumerate(sc):score[j]+=int(z)
 sel=[]
 for j in sorted(range(K),key=lambda j:(-score[j],j)):
  if j in sel:continue
  orbit=sorted({j,J[j]})
  if len(sel)+len(orbit)>20:continue
  sel+=orbit
  if len(sel)==20:break
 sel.sort();assert len(sel)==20;v=v[:,sel];C=C[np.ix_(*[sel]*4)];M=[M[i]for i in sel];sg=[sg[i]for i in sel];J=[sel.index(J[i])for i in sel];K=20
assert K==20 and v.shape==(dim**6,20) and C.shape==(20,)*4 and np.max(abs(v))<=2**20
# independent physical ring operators using local spin ladder coefficients, explicitly assembling sparse rows.
N=dim**6;digs=[tuple((i//dim**k)%dim for k in range(6))for i in range(N)];fac=2 if dim==2 else 1
assert all(np.all(v[[sum(t)-3*(dim-1)!=m for t in digs],a]==0)for a,m in enumerate(M));assert np.array_equal(v[:,J],v[::-1,:]*np.array(sg)[None,:])
mt=np.zeros(C.shape,np.int64);st=np.ones(C.shape,np.int64)
for i in range(4):
 shape=[1]*4;shape[i]=K;mt+=np.array(M).reshape(shape);st*=np.array(sg).reshape(shape)
assert np.all(C[mt!=0]==0)and np.array_equal(C[np.ix_(*[J]*4)],C*st)
assert all(J[J[i]]==i and sg[i]*sg[J[i]]==1 for i in range(K))
G=v.T@v;Hv=np.zeros_like(v);Z=[];R=[]
for i in range(6):
 z=np.array([(2*t[i]-1)if dim==2 else (t[i]-1)for t in digs],np.int64)
 Z.append(v.T@(z[:,None]*v));up=np.zeros_like(v)
 for j,t in enumerate(digs):
  if t[i]<dim-1:up[j+dim**i]=v[j]
 R.append(v.T@up)
for j,t in enumerate(digs):
 for i in range(6):
  k=(i+1)%6;m=(2*t[i]-1)*(2*t[k]-1)if dim==2 else (t[i]-1)*(t[k]-1)
  Hv[j]+=m*v[j]
  for delta in (-1,1):
   if 0<=t[i]+delta<dim and 0<=t[k]-delta<dim:
    Hv[j+delta*(dim**i-dim**k)]+=fac*v[j]
assert N*24*2**40<2**63
H=v.T@Hv;assert np.array_equal(H,H.T)and np.array_equal(G,G.T)
D=[(1,0),(0,1),(-1,1),(-1,0),(0,-1),(1,-1)];P4=list(itertools.product(range(2),range(2)));P8=P4+[(x+2,y)for x,y in P4];assert list(map(tuple,f['R']))==P4
links=[]
for i,a in enumerate(P8):
 for j,b in enumerate(P8):
  if i!=j and (b[0]-a[0],b[1]-a[1])in D[:3]:links.append((i,j,D.index((b[0]-a[0],b[1]-a[1]))))
inside=[(a,b,k)for a,b,k in links if a<4 and b<4];seam=[]
for a,b,k in links:
 if (a<4)!=(b<4):seam.append((a,b-4,k)if a<4 else (b,a-4,(k+3)%6))
seam.sort();assert len(inside)==5 and len(seam)==3 and len(links)==13
assert sorted(map(tuple,w['seam']))==seam
Aorder=sorted({(i,k)for i,j,k in seam});Border=sorted({(j,(k+3)%6)for i,j,k in seam});assert Aorder==list(map(tuple,w['Aorder']))and Border==list(map(tuple,w['Border']))
def op(k,s):
 z=Z[k]+Z[(k+1)%6]if s==0 else R[k]+R[(k+1)%6]
 return z.T if s<0 else z
def rounddiv(x,d):
 assert int(np.abs(x).max())+d//2<2**63
 return np.sign(x)*((np.abs(x)+d//2)//d)
def response(axis,k,s):
 O=rounddiv(op(k,s),2**16);assert 20*int(np.abs(O).max())*int(np.abs(C).max())<2**63
 # independent axis matrix multiplication on flattened leading axis.
 X=np.moveaxis(C,axis,0);Y=(O@X.reshape(K,-1)).reshape(X.shape);return np.moveaxis(rounddiv(Y,2**24),0,axis)
factors={};ind={};arr=[]
for block,order in [('A',Aorder),('B',Border)]:
 for s in(-1,0,1):
  fs=([C]if s==0 else [])+[response(i,k,s)for i,k in order];start=len(arr);arr+=fs;ind[block,s]=slice(start,len(arr))
  for h,F0 in enumerate(fs):
   assert np.all(F0[mt!=s]==0)
   if s==0:assert np.array_equal(F0[np.ix_(*[J]*4)],(1 if h==0 else -1)*F0*st)
  factors[block,s]=fs
 for A,B in zip(factors[block,1],factors[block,-1]):assert np.array_equal(B[np.ix_(*[J]*4)],A*st)
Q=np.stack(arr,axis=-1);flat=Q.reshape(-1,len(arr));nr=len(arr);n=len(flat)
cs={int(s):np.array(x,dtype=object)for s,x in w['coefficients'].items()};assert np.array_equal(cs[-1],cs[1]);aa=np.array([1]+[-1]*len(Aorder));bb=np.array([1]+[-1]*len(Border));assert np.array_equal(cs[0],cs[0]*aa[:,None]*bb[None,:])
for s in(-1,0,1):assert cs[s].shape==(len(factors['A',s]),len(factors['B',-s]))
# exact modular contraction: reuse all-G transformed tensor then insert local O G^{-1} on affected axes.
# local operator keys, independent sum individual interring 3 components
ops={('H',):H}
for k in range(6):
 for s in(-1,0,1):ops[k,s]=op(k,s)
terms=[()]+[((i,('H',)),)for i in range(4)];hkeys=terms[1:].copy()
for i,j,k in inside:
 for s in(-1,0,1):
  key=tuple(sorted(((i,(k,s)),(j,((k+3)%6,-s)))))
  hkeys.append(key);terms.append(key)
for i,j,k in seam:
 for s in(-1,0,1):terms += [((i,(k,s)),),((j,((k+3)%6,-s)),)]
terms=list(dict.fromkeys(terms));print('factors',nr,'terms',len(terms),flush=True)
def nbound(O):return max(max(sum(abs(int(x))for x in r)for r in O),max(sum(abs(int(x))for x in r)for r in O.T))
normmax=max(sum(int(x)**2 for x in flat[:,k])for k in range(nr));ng=nbound(G)
bound=max(normmax*ng**(4-len(key))*math.prod(nbound(ops[z])for i,z in key)for key in terms)
def primegen():
 # Independent 23-bit primes
 i=2**23-1
 while True:
  if all(i%k for k in range(3,math.isqrt(i)+1,2)):yield i
  i-=2
def invmat(A,p):
 a=np.concatenate([A%p,np.eye(K,dtype=np.int64)],axis=1).astype(object)
 for i in range(K):
  j=next((j for j in range(i,K)if a[j,i]%p),None)
  if j is None:return None
  a[[i,j]]=a[[j,i]];a[i]=(a[i]*pow(int(a[i,i]),-1,p))%p
  for j in range(K):
   if j!=i:a[j]=(a[j]-a[j,i]*a[i])%p
 b=a[:,K:].astype(np.int64);assert np.array_equal((A%p)@b%p,np.eye(K,dtype=np.int64));return b
def center(z,p):
 a=z%p;return a-(a>p//2)*p
def trans(A,X,i,p):
 A=center(A,p).astype(np.float64);Y=np.moveaxis(X,i,0);raw=A@Y.reshape(K,-1);assert K*(p//2)**2<2**53 and np.all(raw==np.rint(raw))
 return np.moveaxis(center(raw.astype(np.int64),p).astype(float).reshape(Y.shape),0,i)
def gram(Qp,T,p):
 X=Qp.reshape(n,nr);Y=T.reshape(n,nr);out=np.zeros((nr,nr),np.int64)
 chunk=256;assert chunk*(p//2)**2<2**53
 for i in range(0,n,chunk):
  z=X[i:i+chunk].T@Y[i:i+chunk];assert np.all(z==np.rint(z));out=(out+z.astype(np.int64))%p
 return out
mods=1;res={key:np.zeros((nr,nr),dtype=object)for key in terms}
for p in primegen():
 Gi=invmat(G,p)
 if Gi is None:continue
 Qp=center(Q,p).astype(float);T=Qp
 for axis in range(4):T=trans(G,T,axis,p)
 mats={key:(O%p)@Gi%p for key,O in ops.items()};cache={}
 for key in terms:
  if not key:Y=T
  else:
   first=key[0]
   if first not in cache:cache[first]=trans(mats[first[1]],T,first[0],p)
   Y=cache[first]
   if len(key)>1:Y=trans(mats[key[1][1]],Y,key[1][0],p)
  rr=gram(Qp,Y,p);old=res[key];old+=mods*((rr.astype(object)-old)*pow(mods,-1,p)%p)
 mods*=p
 print('CRT bits',mods.bit_length(),'bound bits',bound.bit_length(),'RSS',resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,flush=True)
 if mods>2*bound:break
for key,Z0 in res.items():
 Z0[Z0>mods//2]-=mods;assert all(abs(int(x))<=bound for x in Z0.flat)
GM=res[()];HH=sum(((fac if len(k)==2 and k[0][1][1]!=0 else 1)*res[k] for k in hkeys),np.zeros_like(GM));assert np.array_equal(GM,GM.T)and np.array_equal(HH,HH.T)
def sub(X,block,s,t):return X[ind[block,s],ind[block,t]]
def contracted(U,V,Cbra,Cket):
 return sum(int(a)*int(b)for a,b in zip(Cbra.flat,(U@Cket@V.T).flat))
norm=energy=0
for s,C0 in cs.items():
 t=-s;ga=sub(GM,'A',s,s);gb=sub(GM,'B',t,t)
 norm+=contracted(ga,gb,C0,C0)
 energy+=contracted(sub(HH,'A',s,s),gb,C0,C0)+contracted(ga,sub(HH,'B',t,t),C0,C0)
 for i,j,k in seam:
  for delta in(-1,0,1):
   if s+delta not in cs:continue
   A=res[((i,(k,delta)),)];B=res[((j,((k+3)%6,-delta)),)]
   energy+=(fac if delta else 1)*contracted(sub(A,'A',s+delta,s),sub(B,'B',t-delta,t),cs[s+delta],C0)
assert norm>0
E=F(energy,norm*(192 if dim==2 else 48));upper=F(math.ceil(E*10**9),10**9);print('INDEPENDENT CRT EXACT',dim,'norm',norm,'energy',energy,'raw',str(E),'upper',str(upper),flush=True)
assert F(w['result']['raw_lower'])<=E<=F(w['result']['raw_upper']) and upper<=F(w['result']['upper'])
