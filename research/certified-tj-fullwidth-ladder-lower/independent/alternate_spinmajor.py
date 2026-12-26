import numpy as np,json,sys,time
from itertools import combinations,product
from math import gcd
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import eigsh
from scipy.optimize import minimize
P=json.loads("[{\"k\":5,\"mode\":\"base\",\"q\":100000,\"mu\":-104108,\"weights\":{\"H_1_0_1_0\":-21034,\"H_1_0_2_1\":-28211,\"K_2_0_1_2\":-33196,\"X_2_0_1_3\":-5214,\"HH_2_0_1_4\":-2508,\"K_2_1_1_5\":546,\"X_2_1_1_6\":-121,\"HH_2_1_1_7\":56,\"K_2_4_1_8\":-19629,\"X_2_4_1_9\":-4136,\"HH_2_4_1_10\":-3462,\"K_2_4_2_11\":-28214,\"X_2_4_2_12\":-5381,\"HH_2_4_2_13\":-1056,\"K_2_5_1_14\":3082,\"X_2_5_1_15\":-1195,\"HH_2_5_1_16\":-4603,\"K_2_6_1_17\":208,\"X_2_6_1_18\":-291,\"HH_2_6_1_19\":-4688},\"cut\":-386658,\"PSD\":[{\"h\":0,\"dim\":252,\"levels\":[{\"scale\":16384,\"rowmax\":79736078668073,\"buffer\":10,\"margin\":2155729040}],\"margin\":2155729040},{\"h\":1,\"dim\":1260,\"levels\":[{\"scale\":16384,\"rowmax\":136066721370348,\"buffer\":10,\"margin\":-625446047},{\"scale\":1024,\"rowmax\":2480132416603850,\"buffer\":333705257,\"margin\":349899336161342}],\"margin\":349899336161342},{\"h\":2,\"dim\":3150,\"levels\":[{\"scale\":16384,\"rowmax\":189656091145936,\"buffer\":10,\"margin\":-6367755528},{\"scale\":1024,\"rowmax\":2484047881390748,\"buffer\":333477699,\"margin\":349637700944747}],\"margin\":349637700944747}],\"rows\":{\"11\":\"-2647159/4400000\",\"13\":\"-3033817/5200000\"},\"width\":2,\"holes\":2,\"L\":11,\"bc\":\"P\"},{\"k\":5,\"mode\":\"full\",\"q\":100000,\"mu\":-104243,\"weights\":{\"H_1_0_1_0\":-3972,\"H_1_0_2_1\":-19823,\"K_2_0_1_2\":-27826,\"X_2_0_1_3\":-6003,\"HH_2_0_1_4\":-268,\"K_2_1_1_5\":747,\"X_2_1_1_6\":-787,\"HH_2_1_1_7\":-3342,\"K_2_4_1_8\":-19879,\"X_2_4_1_9\":-3455,\"HH_2_4_1_10\":-6223,\"K_2_4_2_11\":-24969,\"X_2_4_2_12\":-7125,\"HH_2_4_2_13\":-8057,\"K_2_5_1_14\":104,\"X_2_5_1_15\":-808,\"HH_2_5_1_16\":-9620,\"K_2_6_1_17\":-1256,\"X_2_6_1_18\":-354,\"HH_2_6_1_19\":-2917,\"K_2_0_1_20\":-7006,\"X_2_0_1_21\":-639,\"K_2_0_2_22\":10673,\"X_2_0_2_23\":2162,\"K_2_1_1_24\":-9556,\"X_2_1_1_25\":-766,\"K_2_1_2_26\":6453,\"X_2_1_2_27\":1019,\"K_2_1_3_28\":8218,\"X_2_1_3_29\":4062,\"K_2_2_1_30\":-397,\"X_2_2_1_31\":-2775,\"K_2_2_2_32\":5023,\"X_2_2_2_33\":2230,\"K_2_3_1_34\":3676,\"X_2_3_1_35\":313,\"K_2_3_2_36\":-418,\"X_2_3_2_37\":-916,\"K_2_3_3_38\":2396,\"X_2_3_3_39\":2318,\"K_2_4_1_40\":6939,\"X_2_4_1_41\":1619,\"K_2_4_2_42\":-142,\"X_2_4_2_43\":1221},\"cut\":-386020,\"PSD\":[{\"h\":0,\"dim\":252,\"levels\":[{\"scale\":16384,\"rowmax\":79528305202565,\"buffer\":10,\"margin\":2159638045}],\"margin\":2159638045},{\"h\":1,\"dim\":1260,\"levels\":[{\"scale\":16384,\"rowmax\":132219235147213,\"buffer\":10,\"margin\":-623777669},{\"scale\":1024,\"rowmax\":2479793845255582,\"buffer\":333699381,\"margin\":349893135155719}],\"margin\":349893135155719},{\"h\":2,\"dim\":3150,\"levels\":[{\"scale\":16384,\"rowmax\":182743888100159,\"buffer\":10,\"margin\":-6310086305},{\"scale\":1024,\"rowmax\":2483682017783642,\"buffer\":333504478,\"margin\":349665446926246}],\"margin\":349665446926246}],\"rows\":{\"11\":\"-105773/176000\",\"13\":\"-606069/1040000\"},\"width\":2,\"holes\":2,\"L\":11,\"bc\":\"P\"},{\"k\":3,\"L\":6,\"width\":3,\"holes\":1,\"mode\":\"full\",\"q\":300000,\"mu\":-309106,\"weights\":{\"H_1_0_1_0\":-217517,\"H_1_1_1_1\":-187587,\"K_2_2_1_2\":-76596,\"X_2_2_1_3\":-21521,\"HH_2_2_1_4\":0,\"K_2_3_1_5\":-2273,\"X_2_3_1_6\":-343,\"HH_2_3_1_7\":0,\"K_2_5_1_8\":-17457,\"X_2_5_1_9\":5455,\"HH_2_5_1_10\":0,\"K_2_1_1_11\":0,\"X_2_1_1_12\":-4422,\"K_2_3_1_13\":0,\"X_2_3_1_14\":-16480,\"K_2_5_1_15\":0,\"X_2_5_1_16\":34587,\"K_2_7_1_17\":0,\"X_2_7_1_18\":37846,\"K_2_9_1_19\":0,\"X_2_9_1_20\":-16590,\"K_2_10_1_21\":0,\"X_2_10_1_22\":-4548,\"K_2_12_1_23\":0,\"X_2_12_1_24\":-7220},\"cut\":-953729,\"PSD\":[{\"h\":0,\"dim\":126,\"levels\":[{\"scale\":16384,\"rowmax\":196859028403926,\"buffer\":10,\"margin\":2243711758}],\"margin\":2243711758},{\"h\":1,\"dim\":630,\"levels\":[{\"scale\":16384,\"rowmax\":403038409008530,\"buffer\":10,\"margin\":-159092664},{\"scale\":1024,\"rowmax\":2491212710248717,\"buffer\":332759257,\"margin\":348915340725751}],\"margin\":348915340725751}],\"rows\":{\"1\":\"-554141/900000\"},\"bc\":\"A\"},{\"k\":3,\"L\":6,\"width\":3,\"holes\":2,\"mode\":\"full\",\"q\":300000,\"mu\":-295784,\"weights\":{\"H_1_0_1_0\":-235043,\"H_1_1_1_1\":-102894,\"K_2_2_1_2\":-84981,\"X_2_2_1_3\":-10976,\"HH_2_2_1_4\":-6990,\"K_2_3_1_5\":33326,\"X_2_3_1_6\":-2482,\"HH_2_3_1_7\":3402,\"K_2_5_1_8\":-12470,\"X_2_5_1_9\":-3390,\"HH_2_5_1_10\":10021,\"K_2_1_1_11\":8813,\"X_2_1_1_12\":6300,\"K_2_3_1_13\":-18600,\"X_2_3_1_14\":-10638,\"K_2_5_1_15\":4827,\"X_2_5_1_16\":23711,\"K_2_7_1_17\":-691,\"X_2_7_1_18\":8549,\"K_2_9_1_19\":-16285,\"X_2_9_1_20\":-27651,\"K_2_10_1_21\":1768,\"X_2_10_1_22\":-15494,\"K_2_12_1_23\":3269,\"X_2_12_1_24\":-20296},\"cut\":-965016,\"PSD\":[{\"h\":0,\"dim\":126,\"levels\":[{\"scale\":16384,\"rowmax\":198643857936071,\"buffer\":10,\"margin\":2269268185}],\"margin\":2269268185},{\"h\":1,\"dim\":630,\"levels\":[{\"scale\":16384,\"rowmax\":407788900819276,\"buffer\":10,\"margin\":-60704846},{\"scale\":1024,\"rowmax\":2488206420955616,\"buffer\":332479704,\"margin\":348622109660669}],\"margin\":348622109660669},{\"h\":2,\"dim\":1260,\"levels\":[{\"scale\":16384,\"rowmax\":634831060594638,\"buffer\":10,\"margin\":-3244114388},{\"scale\":1024,\"rowmax\":2496276012412470,\"buffer\":332123248,\"margin\":348240931729725}],\"margin\":348240931729725}],\"rows\":{\"1\":\"-278227/450000\",\"2\":\"-788/1125\"},\"bc\":\"A\"}]")[int(sys.argv[1])];L=P['L'];k=P['k'];mode=P['mode'];J=.5;width=P['width'];N=width*k;holes=P['holes']
pos=[divmod(i,k)for i in range(N)];pairs=list(combinations(range(N),2))
dist=lambda i,j:abs(pos[i][0]-pos[j][0])+abs(pos[i][1]-pos[j][1])
baseK=[];baseX=[];G=[];names=[]
for i,j in pairs:
 if dist(i,j)==1:
  # Local patch coefficients scaled by k-1; transverse rung weight (k-1)/k.
  w=k-1 if pos[i][1]==pos[j][1] else k
  baseK.append((w,'K',i,j,()));baseX.append((w,'X',i,j,()))
def orbit(v,translate,mark):
 out=[]
 for a,b in product((0,1),repeat=2):
  p=[(width-1-pos[i][0]if a else pos[i][0],k-1-pos[i][1]if b else pos[i][1])for i in v]
  if translate:
   y=min(z[1]for z in p);p=[(x,y0-y)for x,y0 in p]
  out.append((tuple(sorted(p[:mark])),tuple(sorted(p[mark:]))))
 return min(out)
def add_family(supports,mark,ops):
 D={}
 for v in supports:D.setdefault(orbit(v,True,mark),{}).setdefault(orbit(v,False,mark),[]).append(v)
 for no,(rel,orb)in enumerate(sorted(D.items())):
  a=list(orb.values())
  for s in range(1,len(a)):
   g=gcd(len(a[0]),len(a[s]))
   for op in ops:
    def ts(v,c):
     i=v[0];j=v[1]if mark==2 else i
     return (c,op,i,j,tuple(v[mark:]))
    T=[ts(v,len(a[s])//g)for v in a[0]]+[ts(v,-len(a[0])//g)for v in a[s]]
    names.append(f'{op}_{mark}_{no}_{s}_{len(G)}');G.append(T)
add_family([(i,)for i in range(N)],1,['H'])
add_family(pairs,2,['K','X','HH'])
if mode=='full':
 add_family([(i,j,h)for i,j in pairs if dist(i,j)==1 for h in range(N)if h not in(i,j)and max(pos[z][1]for z in(i,j,h))-min(pos[z][1]for z in(i,j,h))<=2],2,['K','X'])
print('k',k,'L',L,'dirs',len(G),flush=True)
# Integer projected local CAR, exact all holes 0,1,2 because global h=2.
def build(h):
 ne=N-h;u=(ne+1)//2;mask=lambda s:sum(1<<i for i in s)
 b=[(mask(o),mask(a))for o in combinations(range(N),ne)for a in combinations(o,u)]
 idx={t:i for i,t in enumerate(b)}
 occ,up=np.array(b,dtype=np.int64).T
 hole=np.array([1-((occ>>i)&1)for i in range(N)],dtype=np.int64);spin=np.array([2*((up>>i)&1)-((occ>>i)&1)for i in range(N)],dtype=np.int64)
 pop=np.array([i.bit_count()for i in range(1<<N)])
 ar=np.arange(len(b))
 def matrix(T):
  rr=[];cc=[];vv=[]
  def put(r,c,v):
   v=np.broadcast_to(v,r.shape);m=v!=0;rr.extend(r[m]);cc.extend(c[m]);vv.extend(v[m])
  for g,op,i,j,extra in T:
   fac=np.full(len(b),g,np.int64)
   for h0 in extra:fac*=hole[h0]
   if op=='H':put(ar,ar,fac*hole[i])
   elif op=='HH':put(ar,ar,fac*hole[i]*hole[j])
   elif op=='X':
    put(ar,ar,fac*(spin[i]*spin[j]-(1-hole[i])*(1-hole[j])))
    m=(spin[i]*spin[j]==-1)&(fac!=0)
    dest=np.array([idx[(int(o),int(a)^((1<<i)|(1<<j)))]for o,a in zip(occ[m],up[m])],np.int64);put(dest,ar[m],2*fac[m])
   else:
    m=(hole[i]!=hole[j])&(fac!=0);mm=(1<<i)|(1<<j);bt=((1<<j)-1)^((1<<(i+1))-1)
    dest=np.array([idx[(int(o)^mm,int(a)^mm if a&mm else int(a))]for o,a in zip(occ[m],up[m])],np.int64)
    put(dest,ar[m],-(-1)**pop[occ[m]&bt]*fac[m])
  A=coo_matrix((np.array(vv,np.int64),(np.array(rr,np.int64),np.array(cc,np.int64))),shape=(len(b),len(b))).tocsr();A.eliminate_zeros();assert (A-A.T).nnz==0
  return A
 K=matrix(baseK);X=matrix(baseX);T=[matrix(t)for t in G]
 return K,X,T
from fractions import Fraction as F
from collections import Counter
from scipy.sparse import eye
from math import floor
if not __debug__:raise RuntimeError('asserts required')
q=P['q'];mu=P['mu'];weights=[P['weights'][n]for n in names];cut=P['cut'];assert all(type(a)is int for a in [q,mu,cut,*weights])
assert q%(8*k)==0
def tally(T,at,sign=None):
 C=Counter()
 for g,o,i,j,e in T:
  sg=sign[i]*sign[j]if sign is not None and o=='K'else 1
  C[(o,tuple(sorted((at[i],at[j]))),tuple(sorted(at[a]for a in e)))]+=g*sg
 return C
def clean(C):return {k:v for k,v in C.items()if v}
for f in [lambda x,y:(width-1-x,y),lambda x,y:(x,k-1-y)]:
 per={i:k*f(*pos[i])[0]+f(*pos[i])[1]for i in range(N)}
 for T in [baseK,baseX,*G]:assert clean(tally(T,dict(enumerate(range(N)))))==clean(tally(T,per))

for L0 in ([11,13]if width==2 else [6]):
 E={tuple(sorted((a,b)))for a,b in combinations(product(range(width),range(L0)),2)if (a[0]==b[0] and (a[1]-b[1])%L0 in (1,L0-1))or(a[1]==b[1] and abs(a[0]-b[0])==1)}
 assert len(E)==(2*width-1)*L0
 def physicalsign(e,o):return -1 if P['bc']=='A'and o=='K'and e[0][0]==e[1][0]and abs(e[0][1]-e[1][1])==L0-1 else 1
 C=Counter();D=[Counter()for _ in G];S=Counter()
 for y in range(L0):
  at={i:(x,(r+y)%L0)for i,(x,r)in enumerate(pos)}
  sign={i:(-1)**((r+y)//L0)if P['bc']=='A'else 1 for i,(x,r)in enumerate(pos)}
  assert len(set(at.values()))==N
  C.update(tally(baseK+baseX,at,sign));S.update(at.values())
  for c,T in zip(D,G):c.update(tally(T,at,sign))
 assert C==Counter({(o,e,()):k*(k-1)*physicalsign(e,o)for e in E for o in ('K','X')})
 assert all(not clean(c)for c in D) and S==Counter({p:k for p in product(range(width),range(L0))})
 print('exact signed physical coverage',width,L0,P['bc'],'bonds',len(E),'gauges',len(G),flush=True)
def step(w,m,create):
 b=1<<m
 if bool(w&b)==create:return None
 return w^b,(-1)**((w&(b-1)).bit_count())
def apply(w,seq):
 s=1
 for m,c in seq:
  z=step(w,m,c)
  if z is None:return None
  w,r=z;s*=r
 return w,s
def direct(h,active,terms):
 ne=len(active)-h;u=(ne+1)//2
 # site-major spin orbital words; same order as primary basis, not sign conventions.
 b=[]
 for occ in combinations(active,ne):
  for up in combinations(occ,u):
   b.append(sum(1<<(i+N*(i not in up))for i in occ))
 idx={w:i for i,w in enumerate(b)};rr=[];cc=[];vv=[]
 signs=[(-1)**sum(bool(w&(1<<(N+i))) and bool(w&(1<<j)) for i in active for j in active if i<j)for w in b]
 for col,w in enumerate(b):
  n=[((w>>i)&1)+((w>>(N+i))&1)for i in range(N)]
  z=[((w>>i)&1)-((w>>(N+i))&1)for i in range(N)]
  R=Counter()
  for g,op,i,j,extra in terms:
   if any(k not in active for k in (i,j,*extra)):continue
   if any(n[k] for k in extra):continue
   if op=='H':R[col]+=g*(1-n[i])
   elif op=='HH':R[col]+=g*(1-n[i])*(1-n[j])
   elif op=='K':
    for a,b0 in ((i,j),(j,i)):
     for spin in (0,1):
      z0=apply(w,[(b0+N*spin,False),(a+N*spin,True)])
      if z0 is not None and z0[0] in idx:R[idx[z0[0]]]-=g*z0[1]
   elif op=='X':
    R[col]+=g*(z[i]*z[j]-n[i]*n[j])
    for a,b0 in ((i,j),(j,i)):
     # S^+_a S^-_b, right-most acts first.
     z0=apply(w,[(b0,False),(N+b0,True),(N+a,False),(a,True)])
     if z0 is not None and z0[0] in idx:R[idx[z0[0]]]+=2*g*z0[1]
   else:raise ValueError(op)
  for row,v in R.items():
   if v:rr.append(row);cc.append(col);vv.append(v*signs[row]*signs[col])
 return coo_matrix((np.array(vv,dtype=np.int64),(np.array(rr,dtype=np.int64),np.array(cc,dtype=np.int64))),shape=(len(b),len(b))).tocsr()
def gram(A,buffer):
 assert np.array_equal(A,A.T) and A.dtype==np.int64
 S=2**15;d=int(np.max(np.diag(A)))
 assert d>0
 while d*S*S>=2**52 and S>1:S//=2
 assert d*S*S<2**53
 raw=np.rint(np.linalg.cholesky(A.astype(float)-buffer*np.eye(len(A)))*S)
 assert np.all(np.isfinite(raw)) and np.max(abs(raw))<2**31
 R=raw.astype(np.int64);sums=np.zeros(len(R),dtype=np.int64)
 for k in range(0,len(R),256):
  x=R[:,k:k+256];assert int(np.max(abs(x)))**2*x.shape[1]<2**63
  v=np.sum(x*x,axis=1);assert int(v.max())<2**53 and int(sums.max())<2**53
  sums+=v
 rowmax=int(sums.max());assert rowmax<2**53
 Q=R.astype(float)@R.astype(float).T
 assert np.array_equal(Q,np.rint(Q)) and np.max(abs(Q))<2**53
 assert int(np.max(abs(A)))*S*S+rowmax<2**63
 D=A*S*S-Q.astype(np.int64)
 assert np.array_equal(D,D.T) and int(np.max(abs(D)))*len(D)*2<2**63
 m=int(np.min(2*np.diag(D)-np.sum(abs(D),axis=1)))
 return D,dict(scale=S,rowmax=rowmax,buffer=buffer,margin=m)
def verify(A):
 assert np.array_equal(A,A.T) and int(np.max(abs(A),initial=0))*len(A)*2<2**63
 margin=int(np.min(2*np.diag(A)-np.sum(abs(A),axis=1)))
 if margin>0:return [dict(scale=1,rowmax=0,buffer=0,margin=margin)]
 for buffer in (11,22,33,44,55,66):
  try:D,first=gram(A,buffer)
  except (AssertionError,np.linalg.LinAlgError):continue
  if first['margin']>0:return [first]
  diag=int(np.min(np.diag(D)))
  if diag<=0:continue
  for b2 in sorted(set(max(1,diag//k)for k in (8,16,32,64)),reverse=True):
   try: D2,second=gram(D,b2)
   except (AssertionError,np.linalg.LinAlgError):continue
   if second['margin']>0:return[first,second]
 raise RuntimeError('exact PSD failed')

M=[]
for h in range(holes+1):
 K,X,T=build(h);d=K.shape[0]
 if '--car'in sys.argv:
  for A,tt in zip([K,X,*T],[baseK,baseX,*G]):
   assert (A-direct(h,tuple(range(N)),tt)).nnz==0
 coeff=[q//k,q//(8*k),*weights];mats=[K,X,*T]
 bound=sum(abs(w)*int(np.max(abs(A.data),initial=0)) for w,A in zip(coeff,mats))+abs(mu*h+cut)
 assert bound*d*d<2**63
 A=(sum(w*A for w,A in zip(coeff,mats)if w)-(mu*h+cut)*eye(d,dtype=np.int64,format='csr')).toarray()
 lev=verify(A);M.append(dict(h=h,dim=d,levels=lev,margin=lev[-1]['margin']))
 assert lev[-1]['margin']>0
 print('exact PSD and literal CAR if requested',h,d,lev[-1]['margin'],flush=True)
rows={str(j):str(F(j*cut+2*k*mu,2*j*(k-1)*q))for j in(11,13)}if width==2 else {str(h):str(F(L*cut+h*k*mu,width*L*(k-1)*q))for h in range(1,holes+1)}
assert rows==P['rows']
print('EXACT CASE PASS',sys.argv[1],rows,flush=True)
