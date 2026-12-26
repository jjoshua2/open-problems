import numpy as np,json,sys,time
from itertools import combinations,product
from math import gcd
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import eigsh
from scipy.optimize import minimize
L=int(sys.argv[1]);k=int(sys.argv[2]);mode=sys.argv[3];J=.5;width=3;N=width*k;holes=int(sys.argv[4])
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
def screen():
 B=[build(h)for h in range(holes+1)];print('dims',[b[0].shape[0]for b in B],flush=True)
 rng=np.random.default_rng(1234);start=[rng.standard_normal(b[0].shape[0])for b in B];cache={}
 def ev(p):
  key=tuple(p[:-1])
  if cache.get('key')==key:return cache['res']
  E=[];D=[]
  for h,(K,X,T)in enumerate(B):
   A=(K+J/4*X)/k+sum(w*M for w,M in zip(p[1:-1],T))
   l,v=eigsh(A,k=1,which='SA',tol=1e-8,v0=start[h],maxiter=3000,ncv=24);l=l[0];v=v[:,0];start[h]=v+1e-3*rng.standard_normal(len(v))
   E.append(l-p[0]*h);D.append([-h,*[float(v@(M@v))for M in T],-1])
  cache.update(key=key,res=(np.array(E),np.array(D)));return cache['res']
 def objective(p):return -(p[-1]/(width*(k-1))+p[0]*k*holes/(width*L*(k-1)))
 def grad(p):v=np.zeros_like(p);v[[0,-1]]=[-k*holes/(width*L*(k-1)),-1/(width*(k-1))];return v
 p=np.zeros(len(G)+2);p[0]=-2;p[-1]=min(ev(p)[0])
 if len(sys.argv)>5:
  z=json.loads(sys.argv[5]);p[0]=z['mu'];p[1:-1]=[z['weights'].get(n,0)for n in names];p[-1]=min(ev(p)[0])
 best=[-1e9,None];cnt=[0]
 def cb(p):
  cnt[0]+=1;q=p.copy();q[-1]=min(ev(p)[0]);score=-objective(q)
  if score>best[0]:best[:]=[score,q]
  if cnt[0]%5==0:print(cnt[0],score,best[0],flush=True)
 cb(p)
 res=minimize(objective,p,jac=grad,constraints=[dict(type='ineq',fun=lambda p:ev(p)[0]-p[-1],jac=lambda p:ev(p)[1])],method='SLSQP',bounds=[(-8,8)]+[(-2,2)]*len(G)+[(None,None)],callback=cb,options=dict(maxiter=75,ftol=1e-10));cb(res.x)
 p=best[1];print('RESULT',json.dumps(dict(L=L,k=k,width=width,holes=holes,mode=mode,mu=p[0],weights=dict(zip(names,p[1:-1])),cut=p[-1],floor=best[0],sector_E=ev(p)[0].tolist())),flush=True)
if __name__=='__main__':screen()
