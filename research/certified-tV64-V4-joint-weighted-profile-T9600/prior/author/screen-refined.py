import numpy as np,sys,json,itertools,time
from collections import defaultdict
from scipy.sparse import coo_matrix,diags,csr_matrix
from scipy.sparse.linalg import eigsh
from scipy.optimize import minimize
from math import lcm
from fractions import Fraction as F
old=json.loads("[{\"X\":4,\"Y\":4,\"V\":1,\"q\":100000,\"alpha\":91674,\"Q\":24,\"hop\":[[0,1,20763],[0,4,20763],[2,3,20763],[3,7,20763],[8,12,20763],[11,15,20763],[12,13,20763],[14,15,20763],[1,2,48665],[4,8,48665],[7,11,48665],[13,14,48665],[1,5,120247],[2,6,120247],[4,5,120247],[6,7,120247],[8,9,120247],[9,13,120247],[10,11,120247],[10,14,120247],[5,6,219359],[5,9,219359],[6,10,219359],[9,10,219359]],\"zz\":[[0,1,48219],[0,4,48219],[2,3,48219],[3,7,48219],[8,12,48219],[11,15,48219],[12,13,48219],[14,15,48219],[1,2,53316],[4,8,53316],[7,11,53316],[13,14,53316],[1,5,101352],[2,6,101352],[4,5,101352],[6,7,101352],[8,9,101352],[9,13,101352],[10,11,101352],[10,14,101352],[5,6,247542],[5,9,247542],[6,10,247542],[9,10,247542],[0,2,31756],[0,8,31756],[1,3,31756],[3,11,31756],[4,12,31756],[7,15,31756],[12,14,31756],[13,15,31756],[1,9,-31756],[2,10,-31756],[4,6,-31756],[5,7,-31756],[5,13,-31756],[6,14,-31756],[8,10,-31756],[9,11,-31756],[0,5,25003],[3,6,25003],[9,12,25003],[10,15,25003],[5,10,-108384],[6,9,-108384],[1,4,21929],[2,7,21929],[8,13,21929],[11,14,21929],[1,6,3630],[2,5,3630],[4,9,3630],[5,8,3630],[6,11,3630],[7,10,3630],[9,14,3630],[10,13,3630],[0,6,-12396],[0,9,-12396],[3,5,-12396],[3,10,-12396],[5,12,-12396],[6,15,-12396],[9,15,-12396],[10,12,-12396],[1,10,30684],[2,9,30684],[4,10,30684],[5,11,30684],[5,14,30684],[6,8,30684],[6,13,30684],[7,9,30684],[1,7,-18288],[1,8,-18288],[2,4,-18288],[2,11,-18288],[4,13,-18288],[7,14,-18288],[8,14,-18288],[11,13,-18288],[0,10,2786],[3,9,2786],[5,15,2786],[6,12,2786],[1,11,-2786],[2,8,-2786],[4,14,-2786],[7,13,-2786]],\"uniform\":-0.5987307942458864,\"opt\":-0.5290625214154909,\"success\":true,\"iterations\":22},{\"X\":4,\"Y\":4,\"V\":2,\"q\":100000,\"alpha\":100000,\"Q\":24,\"hop\":[[0,1,12387],[0,4,12387],[2,3,12387],[3,7,12387],[8,12,12387],[11,15,12387],[12,13,12387],[14,15,12387],[1,2,58487],[4,8,58487],[7,11,58487],[13,14,58487],[1,5,157697],[2,6,157697],[4,5,157697],[6,7,157697],[8,9,157697],[9,13,157697],[10,11,157697],[10,14,157697],[5,6,201345],[5,9,201345],[6,10,201345],[9,10,201345]],\"zz\":[[0,1,118198],[0,4,118198],[2,3,118198],[3,7,118198],[8,12,118198],[11,15,118198],[12,13,118198],[14,15,118198],[1,2,103892],[4,8,103892],[7,11,103892],[13,14,103892],[1,5,186574],[2,6,186574],[4,5,186574],[6,7,186574],[8,9,186574],[9,13,186574],[10,11,186574],[10,14,186574],[5,6,486564],[5,9,486564],[6,10,486564],[9,10,486564],[0,2,47490],[0,8,47490],[1,3,47490],[3,11,47490],[4,12,47490],[7,15,47490],[12,14,47490],[13,15,47490],[1,9,-47490],[2,10,-47490],[4,6,-47490],[5,7,-47490],[5,13,-47490],[6,14,-47490],[8,10,-47490],[9,11,-47490],[0,5,84877],[3,6,84877],[9,12,84877],[10,15,84877],[5,10,-443522],[6,9,-443522],[1,4,89256],[2,7,89256],[8,13,89256],[11,14,89256],[1,6,23814],[2,5,23814],[4,9,23814],[5,8,23814],[6,11,23814],[7,10,23814],[9,14,23814],[10,13,23814],[0,6,-24217],[0,9,-24217],[3,5,-24217],[3,10,-24217],[5,12,-24217],[6,15,-24217],[9,15,-24217],[10,12,-24217],[1,10,50995],[2,9,50995],[4,10,50995],[5,11,50995],[5,14,50995],[6,8,50995],[6,13,50995],[7,9,50995],[1,7,-26778],[1,8,-26778],[2,4,-26778],[2,11,-26778],[4,13,-26778],[7,14,-26778],[8,14,-26778],[11,13,-26778],[0,10,-5488],[3,9,-5488],[5,15,-5488],[6,12,-5488],[1,11,5488],[2,8,5488],[4,14,5488],[7,13,5488]],\"uniform\":-0.2753429304454047,\"opt\":-0.33356153169569036,\"success\":true,\"iterations\":13},{\"X\":4,\"Y\":4,\"V\":4,\"q\":100000,\"alpha\":100000,\"Q\":24,\"hop\":[[0,1,5540],[0,4,5540],[2,3,5540],[3,7,5540],[8,12,5540],[11,15,5540],[12,13,5540],[14,15,5540],[1,2,21865],[4,8,21865],[7,11,21865],[13,14,21865],[1,5,165105],[2,6,165105],[4,5,165105],[6,7,165105],[8,9,165105],[9,13,165105],[10,11,165105],[10,14,165105],[5,6,236845],[5,9,236845],[6,10,236845],[9,10,236845]],\"zz\":[[0,1,242745],[0,4,242745],[2,3,242745],[3,7,242745],[8,12,242745],[11,15,242745],[12,13,242745],[14,15,242745],[1,2,196272],[4,8,196272],[7,11,196272],[13,14,196272],[1,5,359525],[2,6,359525],[4,5,359525],[6,7,359525],[8,9,359525],[9,13,359525],[10,11,359525],[10,14,359525],[5,6,999188],[5,9,999188],[6,10,999188],[9,10,999188],[0,2,101016],[0,8,101016],[1,3,101016],[3,11,101016],[4,12,101016],[7,15,101016],[12,14,101016],[13,15,101016],[1,9,-101016],[2,10,-101016],[4,6,-101016],[5,7,-101016],[5,13,-101016],[6,14,-101016],[8,10,-101016],[9,11,-101016],[0,5,192545],[3,6,192545],[9,12,192545],[10,15,192545],[5,10,-966972],[6,9,-966972],[1,4,194381],[2,7,194381],[8,13,194381],[11,14,194381],[1,6,48280],[2,5,48280],[4,9,48280],[5,8,48280],[6,11,48280],[7,10,48280],[9,14,48280],[10,13,48280],[0,6,-50161],[0,9,-50161],[3,5,-50161],[3,10,-50161],[5,12,-50161],[6,15,-50161],[9,15,-50161],[10,12,-50161],[1,10,100920],[2,9,100920],[4,10,100920],[5,11,100920],[5,14,100920],[6,8,100920],[6,13,100920],[7,9,100920],[1,7,-50759],[1,8,-50759],[2,4,-50759],[2,11,-50759],[4,13,-50759],[7,14,-50759],[8,14,-50759],[11,13,-50759],[0,10,-1124],[3,9,-1124],[5,15,-1124],[6,12,-1124],[1,11,1124],[2,8,1124],[4,14,1124],[7,13,1124]],\"uniform\":-0.23247679410106992,\"opt\":-0.17792103918676316,\"success\":true,\"iterations\":17}]")
L=4;M=16;coords=[(i%4,i//4) for i in range(M)]
def symmap(x,y,g):
 if g&1:x=3-x
 if g&2:y=3-y
 if g&4:x,y=y,x
 return x+4*y
perms=[[symmap(x,y,g)for x,y in coords]for g in range(8)]
def orbit(t):
 # t=(type,hop tuple sorted or (),density tuple sorted)
 kind,h,z=t
 return tuple(sorted(set((kind,tuple(sorted(p[i]for i in h)),tuple(sorted(p[i]for i in z)))for p in perms)))
def transkey(t):
 # normalize translation under all D4 orientations. Torus actual coverage checked separately later.
 out=[]
 for kind,h,z in orbit(t):
  p=h+z;u=min(coords[i][0]for i in p);v=min(coords[i][1]for i in p)
  a=tuple(sorted((coords[i][0]-u,coords[i][1]-v) for i in h));b=tuple(sorted((coords[i][0]-u,coords[i][1]-v) for i in z))
  out.append((kind,a,b))
 return min(out)
edges=[(i,j)for i,j in itertools.combinations(range(M),2)if sum(abs(a-b)for a,b in zip(coords[i],coords[j]))==1];Q=len(edges)
terms=set()
for e in edges:terms.add(('K',e,()))
for p in itertools.combinations(range(M),2):terms.add(('Z',(),p))
# connected tetrominoes plus rectangular 2x2 and compact disconnected 2x3
for p in itertools.combinations(range(M),4):
 x=[coords[i][0]for i in p];y=[coords[i][1]for i in p]
 if (max(x)-min(x)+1)*(max(y)-min(y)+1)<=6 or max(x)-min(x)+max(y)-min(y)<=3:terms.add(('Z',(),p))
 for e in itertools.combinations(p,2):
  if e not in edges:continue
  z=tuple(i for i in p if i not in e)
  if (max(x)-min(x)+1)*(max(y)-min(y)+1)<=6:terms.add(('K',e,z))
groups=defaultdict(set)
for t in terms:groups[transkey(t)].add(orbit(t))
basis=[]
for k,ss in sorted(groups.items()):
 ss=sorted(ss)
 for a in ss[:-1]:basis.append((a,ss[-1]))
print('terms',len(terms),'groups',len(groups),'gauge',len(basis),flush=True)
# reduce candidate gauge list to physically important terms by gradient screening at old witness.
def matrix_for(n):
 st=np.array([sum(1<<i for i in p)for p in itertools.combinations(range(M),n)],np.int64)
 loc={int(s):i for i,s in enumerate(st)}
 zz=np.array([2*((st>>i)&1)-1 for i in range(M)],dtype=np.int64)
 cache={}
 def mat(t):
  if t in cache:return cache[t]
  kind,h,z=t;d=np.prod(zz[list(z)],axis=0) if z else np.ones(len(st),np.int64)
  if kind=='Z':A=diags(d,format='csr')
  else:
   i,j=h;cs=np.flatnonzero(((st>>i)^(st>>j))&1)
   rs=np.array([loc[int(st[c])^((1<<i)|(1<<j))]for c in cs])
   mask=((1<<j)-(1<<(i+1)))
   vv=np.array([-(-1)**((int(st[c])&mask).bit_count())for c in cs])*d[cs]
   A=coo_matrix((vv,(rs,cs)),shape=(len(st),len(st))).tocsr()
  cache[t]=A;return A
 def orb(a):
  return sum((mat(t)for t in a),csr_matrix((len(st),len(st))))/len(a)
 G=[orb(a)-orb(b)for a,b in basis]
 H=sum((mat(('K',e,()))for e in edges),csr_matrix((len(st),len(st))))
 base=[]
 for w in old:
  A=sum((v/w['q']*mat(('K',(i,j),()))for i,j,v in w['hop']),csr_matrix(H.shape))+sum((v/(4*w['q'])*mat(('Z',(),(i,j)))for i,j,v in w['zz']),csr_matrix(H.shape))
  base.append(A.tocsr())
 return H,G,base
active=[6,7,8];dat={n:matrix_for(n)for n in active};print('matrices done',flush=True)
Kfree=-.791053391
for l,w in enumerate(old):
 if False:continue
 V=w['V'];alpha=w['alpha']/w['q'];vec={}
 gr=[]
 for n,(H,G,B) in dat.items():
  e,v=eigsh(B[l],k=1,which='SA',tol=1e-9);v=v[:,0];vec[n]=v;gr.append((e[0],np.array([v@(g@v)for g in G])))
 print('V',V,'base',[(e,2*e/Q+(1-alpha)*Kfree+V/2)for e,g in gr],flush=True)
 # select all old-variable gauges, plus highest 24 quartic gradients
 ids=[i for i,(a,b)in enumerate(basis)if len(a[0][1])+len(a[0][2])==2]
 score=np.max(np.abs([g for e,g in gr]),axis=0)
 extra=sorted((i for i in range(len(basis))if i not in ids),key=lambda i:-score[i])[:48];ids+=extra
 print('selected',len(ids),'quartic grad',score[extra[:4]],flush=True)
 def fg(x):
  vals=[];gs=[]
  for n,(H,G,B) in dat.items():
   A=B[l]+x[0]*H
   for c,i in zip(x[1:],ids):
    if c:A=A+c*G[i]
   ev,vs=eigsh(A,k=3,which='SA',v0=vec[n]+1e-3*np.random.default_rng(n).normal(size=len(vec[n])),tol=1e-8);vec[n]=vs[:,0]
   for lev,v in zip(ev,vs.T):
    vals.append(lev);gs.append(np.array([v@(H@v),*(v@(G[i]@v)for i in ids)]))
  lo=min(vals);wt=np.exp(-(np.array(vals)-lo)/.003);val=lo-.003*np.log(wt.sum());wt/=wt.sum()
  g=2/Q*(np.array(gs).T@wt);g[0]-=Kfree
  lb=2*val/Q+(1-alpha-x[0])*Kfree+V/2
  return -lb,-g
 x=np.zeros(len(ids)+1)
 r=minimize(fg,x,jac=True,method='L-BFGS-B',bounds=[(-alpha,1-alpha)]+[(-5,5)]*len(ids),options={'maxiter':70,'ftol':1e-10,'gtol':1e-6,'maxls':20})
 print('OPT',V,-r.fun,r.nit,r.success,flush=True)
 # local integer A=4qH. Existing K and Z weights exact old. Round new per term preserving total gauge exactly.
 q=w['q'];alpha_new=round((alpha+r.x[0])*q);c=defaultdict(int)
 for i,j,z in w['hop']:c['K',(i,j),()]+=4*(z+alpha_new-w['alpha'])
 for i,j,z in w['zz']:c['Z',(),(i,j)]+=z
 for x,i in zip(r.x[1:],ids):
  a,b=basis[i];ll=lcm(len(a),len(b));v=round(x*4*q/ll)*ll
  for t in a:c[t]+=v//len(a)
  for t in b:c[t]-=v//len(b)
 out={'V':V,'q':q,'alpha':alpha_new,'Q':Q,'coeff':[[k,list(h),list(z),v]for (k,h,z),v in sorted(c.items())if v],'opt':-r.fun}
 print('WITNESS',json.dumps(out),flush=True)
