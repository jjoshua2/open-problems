
import sys,os,json
sys.path.insert(0,"qmbl_tj_gauges")
from screen import *
from itertools import product
def key(v,trans):
 a=[]
 for r in zip(*(d4(pos[i])for i in v)):
  if trans:
   x=min(p[0]for p in r);y=min(p[1]for p in r);r=[(p[0]-x,p[1]-y)for p in r]
  a.append((tuple(sorted(r[:2])),tuple(sorted(r[2:]))))
 return min(a)
for ns,ops in [(1,['HH']),(2,['K','X','HH'])]:
 D={}
 for i,j in pairs:
  if dist(i,j)!=(0,1):continue
  for sp in combinations([z for z in range(9)if z not in(i,j)],ns):
   v=(i,j,*sp);D.setdefault(key(v,True),{}).setdefault(key(v,False),[]).append(v)
 for no,(k,orbits)in enumerate(sorted(D.items())):
  v=list(orbits.values())
  for ix in range(1,len(v)):
   g=np.gcd(len(v[0]),len(v[ix]))
   for op in ops:
    add(f'{op} H{ns}plus_shape{no}_{ix}',[(int(len(v[ix])//g),op,i,j,tuple(sp))for i,j,*sp in v[0]]+[(-int(len(v[0])//g),op,i,j,tuple(sp))for i,j,*sp in v[ix]])
print('new gauge dimensions',len(G),flush=True)
Lx,Ly=map(int,sys.argv[1:3]);J=.4;density=.125;mode='full'
# clip all translated windows by open rectangle. D4 maps rectangles onto same top-left representative.
C=Counter()
for x,y in product(range(-2,Lx),range(-2,Ly)):
 sites=tuple(i for i,(a,b)in enumerate(pos)if 0<=x+a<Lx and 0<=y+b<Ly)
 if not sites:continue
 shape=tuple(sorted((len(set(pos[i][0]for i in sites)),len(set(pos[i][1]for i in sites)))))
 # Need D4 transforms not arbitrary shifts: clips always anchored to corner, except full axis.
 C[shape]+=1
S=sorted(C);M=len(S);V=Lx*Ly
B={};meta=[]
for j,(a,b)in enumerate(S):
 active=tuple(3*x+y for x in range(a)for y in range(b))
 for h in range(len(active)+1):B[j,h]=build(h,active);meta.append((j,h))
# only exact independent gauges (base, simple/full)
allow=list(range(len(G))) if mode=='full' else (list(range(13))if mode=='simple'else list(range(11)))
print('shapes',C,'dims',[B[k][0].shape[0]for k in meta],flush=True)
# r=0 fixed to isolate gauged cluster absent hole kinetic reserve, because P best r=0
rng=np.random.default_rng(123);start={k:rng.standard_normal(B[k][0].shape[0])for k in meta};cache={}
def ev(p):
 key=tuple(p[:-M])
 if cache.get('key')==key:return cache['res']
 E=[];D=[]
 for k in meta:
  j,h=k;K,X,T=B[k];A=K+(J/4)*X+sum(p[l+1]*T[i]for l,i in enumerate(allow))
  if A.shape[0]==1:l=A[0,0];v=np.ones(1)
  else:l,v=eigsh(A,k=1,which='SA',v0=start[k],tol=2e-8,ncv=24,maxiter=5000);l=l[0];v=v[:,0];start[k]=v+1e-3*rng.standard_normal(len(v))
  E.append(l-p[0]*h);D.append([-h,*[float(v@(T[i]@v))for i in allow]])
 R=np.zeros((len(meta),M))
 for i,(j,h)in enumerate(meta):R[i,j]=-1
 res=(np.array(E),np.c_[D,R]);cache.update(key=key,res=res);return res
weights=np.array([C[s]for s in S])/(6*V)
def fun(p):return -(p[-M:]@weights+p[0]*1.5*density)
def jac(p):r=np.zeros_like(p);r[0]=-1.5*density;r[-M:]=-weights;return r
def con(p):return ev(p)[0]-np.array([p[-M+j]for j,h in meta])
def clip(p):
 q=p.copy();E,_=ev(p)
 for j in range(M):q[-M+j]=min(E[i]for i,(j0,h)in enumerate(meta)if j==j0)
 return q
p=np.zeros(len(allow)+1+M);prior=json.load(open('qmbl_tj_gauges/proposal_open_8x8_0.4_0.125_full.json' if Lx<10 else 'qmbl_tj_gauges/proposal_open_12x12_0.4_0.125_full.json'));p[0]=prior['mu'];p[1:-M]=[prior['weights'].get(names[i],0)for i in allow];p=clip(p)
print('warm',-fun(p),flush=True)
best=[-1e9,None];cnt=[0]
def cb(p):
 cnt[0]+=1;q=clip(p);z=-fun(q)
 if z>best[0]:
  best[:]=[z,q.copy()];pass
 if cnt[0]%5==0:print(cnt[0],z,'best',best[0],flush=True)
cb(p)
res=minimize(fun,p,jac=jac,constraints=[{'type':'ineq','fun':con,'jac':lambda p:ev(p)[1]}],method='SLSQP',bounds=[(-8,8)]+[(-2,2)]*len(allow)+[(None,None)]*M,callback=cb,options={'maxiter':60,'ftol':1e-9})
cb(res.x);print(res.message,'best',best[0],flush=True)

p=clip(best[1]);E,_=ev(p)
print('RESULT',json.dumps(dict(J=J,Lx=Lx,Ly=Ly,r=0,mu=p[0],weights={names[i]:p[k+1]for k,i in enumerate(allow)},floor=-fun(p),shape_E={str(s):float(p[-M+j])for j,s in enumerate(S)})),flush=True)
