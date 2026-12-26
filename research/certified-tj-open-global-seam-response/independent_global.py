from fractions import Fraction as F
from itertools import combinations,product
from math import ceil,floor
import json,sys
D,T,S,R,W,BC,MC=(json.load(open(x))for x in sys.argv[1:8])
B=dict(X=4,Y=4,Z=D['tileZ'],E=D['tileE'],n=T['n'],Sz=T['Sz'],R=[dict(m,sp=j)for m in D['matrices']for j in (0,1)])
for z in [B]+S:
 z['nu'],z['nd']=(7,7)if z is B else (4,3)
 assert sum(map(F,z['n']))==z['nu']+z['nd'] and sum(map(F,z['Sz']))==F(z['nu']-z['nd'],2)
def tile(x,y,sg):
 a=next(a for a in [B]+S if (a['X'],a['Y'])==(x,y))
 if sg==1:return a
 assert sg==-1
 return dict(a,nu=a['nd'],nd=a['nu'],Sz=[str(-F(z))for z in a['Sz']],R=[dict(r,sp=1-r['sp'])for r in a['R']])
def local(A,B,es,da,sp):
 def extract(z,d):
  r=next(x for x in z['R']if x['sp']==sp and x['d']==d)
  ids=r.get('sites',list(range(z['X']*z['Y'])));Z=int(z['Z'])
  return { (i,j):(F(int(r['G'][a][b]),Z),F(int(r['H'][a][b]),10*Z))for a,i in enumerate(ids)for b,j in enumerate(ids)}
 x,y=extract(A,da),extract(B,-da)
 g=h=F(0)
 for i,j in es:
  for k,l in es:
   a,b=x[i,k];c,d=y[j,l];g+=a*c;h+=a*d+b*c
 return g,h
for out in W:
 r=next(z for z in R if z['id']==out['id']);X,Y=out['X'],out['Y'];N=X*Y;ts=[];owner={}
 for a,(x,y,l,m,sg) in enumerate(r['tiles']):
  ts.append(tile(l,m,sg))
  for P in product(range(x,x+l),range(y,y+m)):
   assert P not in owner;owner[P]=(a,(P[0]-x)*m+P[1]-y)
 assert len(owner)==N and sum(z['nu']for z in ts)==sum(z['nd']for z in ts)==7*N//16
 E=[(a,b)for a,b in combinations(sorted(owner),2)if sum(abs(x-y)for x,y in zip(a,b))==1]
 pairs={};internal=[]
 for x,y in E:
  a,i=owner[x];b,j=owner[y]
  if a==b:internal.append((a,i,j));continue
  if a>b:a,b,i,j=b,a,j,i
  pairs.setdefault((a,b),[]).append((i,j))
 assert len(E)==r['bonds']==2*N-X-Y and len(internal)==r['internal_bonds'] and sum(map(len,pairs.values()))==r['seam_bonds']
 assert {tuple(p):sorted(map(tuple,es))for p,es in out['pairs']}=={p:sorted(es)for p,es in pairs.items()}
 # bipartition by independent BFS, not tile indexing; literal connectivity.
 color={0:0};pending=[0]
 for a in pending:
  for x,y in pairs:
   if a not in (x,y):continue
   b=y if a==x else x
   if b not in color:color[b]=1-color[a];pending.append(b)
   else:assert color[b]!=color[a]
 assert len(color)==len(ts)
 n=[list(map(F,z['n']))for z in ts];sz=[list(map(F,z['Sz']))for z in ts];et=[F(z['E'])for z in ts]
 def ext(p,ee):
  a,b=p;v=sum(n[a][i]*n[b][j]/10-F(2,5)*sz[a][i]*sz[b][j]for i,j in ee);assert v>=0;return v
 seed=sum(et)-sum(ext(p,e)for p,e in pairs.items());assert seed==F(out['seed'])==F(r['raw_upper'])
 g0=h0=ret=F(0);pairGH={}
 expected={(tuple(z['pair']),z['da'],z['sp']):z for z in out['pairrows']}
 for p,e in pairs.items():
  a,b=p;pairGH[p]=[F(0),F(0)]
  for da,sp in product([1,-1],[0,1]):
   g,h=local(ts[a],ts[b],e,da,sp);z=expected[p,da,sp]
   assert g==F(z['g'])>=0 and h==F(z['h'])
   # Explicit minimum over all occupancy subsets of affected seam endpoints, independent sorted trick.
   rem=F(0);affected={a:ts[a]['X']*ts[a]['Y']-ts[a]['nu']-ts[a]['nd']-da,b:ts[b]['X']*ts[b]['Y']-ts[b]['nu']-ts[b]['nd']+da}
   for q,ee in pairs.items():
    hits=set(q)&set(p)
    if q==p:continue
    if not hits:rem+=ext(q,ee);continue
    assert len(hits)==1;hit=next(iter(hits));ix=q.index(hit);un=q[1-ix]
    assert len({v[ix]for v in ee})==len(ee)
    weights=[n[un][v[1-ix]]-2*abs(sz[un][v[1-ix]])for v in ee];assert min(weights)>=0
    k=max(0,len(ee)-affected[hit]);rem+=min(sum(v,F(0))for v in combinations(weights,k))/10
   assert rem==F(z['retain'])
   g0+=g;h0+=h+g*(sum(et)-et[a]-et[b]);ret+=g*rem
   pairGH[p][0]+=g;pairGH[p][1]+=h
 assert g0==F(out['norm']) and h0-ret==F(out['Hdiag']) and ret==F(out['ret'])
 def val(b):return (seed+2*b*g0+b*b*(h0-ret))/(1+b*b*g0)
 assert val(F(D['coef']))==F(out['heldout'])<seed
 grid=[F(-i,1000)for i in range(501)];U=F(out['globalU']);assert U==val(F(out['b']))==min(map(val,grid))<seed and ceil(U*10**12)==out['outward12']
 # Independently validate all disjoint matching control subsets and all integer grid coefficients.
 mat=next((z for z in MC if z['id']==out['id']),None)
 if mat:
  assert all(z['X']==z['Y']==4 for z in ts)
  found=[]
  # coordinate bond orientation, alternate selection by even/odd lower origin parity.
  for axis in [0,1]:
   for shift in [0,1]:
    M=[]
    for p in pairs:
     pa,pb=(r['tiles'][i][:2]for i in p)
     if pa[1-axis]!=pb[1-axis]:continue
     if min(pa[axis],pb[axis])//4%2==shift:M.append(p)
    if not M:continue
    found.append((axis,shift,set(M)));assert len({i for p in M for i in p})==2*len(M)
    m=next(z for z in mat['matches']if (z['a'],z['shift'])==(axis,shift));assert set(map(tuple,m['M']))==set(M)
    def match(b):
     fac={i:F(1)for i in range(len(ts))};out=(len(ts)-2*len(M))*et[0]
     for p in M:
      g,h=pairGH[p];den=1+b*b*g;out+=(et[p[0]]+et[p[1]]-ext(p,pairs[p])+2*b*g+b*b*h)/den
      for i in p:fac[i]=1/den
     return out-sum(ext(p,e)*fac[p[0]]*fac[p[1]]for p,e in pairs.items()if p not in M)
    u=F(m['U']);assert u==match(F(m['b']))==min(map(match,grid))>=U
  assert len(found)==len(mat['matches']) and F(mat['chosen'])==U
 K=N*F(r['hole_kinetic_lower']);J=F(2,5)
 assert F(out['singlet'])==(K-U)/(J*len(E)) and F(out['singletold'])==(K-seed)/(J*len(E))
 assert out['Smax']==floor(7*N//16-(K-U)/(4*J)) and out['Smaxold']==floor(7*N//16-(K-seed)/(4*J))
 h=N//8;C=-F(16,5)*h-F(1,10)*(N-h+2*len(E))
 geom=2*h-min(i+j for i in range(1,X+1)for j in range(1,Y+1)if i*j>=h)
 a=min(F(geom),(U-C)/F(9,5));o=min(F(geom),(seed-C)/F(9,5))
 k=next(z for z in BC if z['id']==out['id'])
 assert C==F(k['C']) and geom==k['geom'] and a==F(k['newA']) and o==F(k['oldA']) and U-C==F(k['new_joint']) and seed-C==F(k['old_joint'])
 print(out['id'],len(E),len(expected),'all pair tensors & upper & matching & joint boundary PASS',float(U),float(a))
