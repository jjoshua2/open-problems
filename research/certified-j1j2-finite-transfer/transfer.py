"""Independent exact finite J1J2 transfers of pinned prior MAG/Heisenberg witnesses."""
from fractions import Fraction as F
from collections import Counter,defaultdict
from itertools import product,combinations
from pathlib import Path
from math import isqrt
import sys,json,csv,hashlib,os
base=Path(__file__).resolve().parent.parent
sys.path.insert(0,str(Path(__file__).resolve().parent/'mag'))
# Compile and import only pinned existing user MAG checker.
import proof
from optimize import Problem

CERT={F(1,5):'j1-5',F(2,5):'j2-5',F(1,2):'j1-2',F(3,5):'j3-5',F(7,10):'j7-10',F(4,5):'j4-5',F(1):'j1'}

def pinned():
 z=json.load(open('mag_git_blobs.json'));assert z['commit']=='f35704a5112d7a7295f76b84851bd9cad778d885'
 for row in z['files']:
  raw=Path(row['path']).read_bytes();sha=hashlib.sha1(f'blob {len(raw)}\0'.encode()+raw).hexdigest();assert sha==row['sha'],row['path']

def verify_mag():
 out={}
 for h,name in CERT.items():
  path=f'mag/certificates/{name}_4x4_r5.json';z=json.load(open(path));assert F(z['coupling'])==h
  # New torus 24x24, cylinder parent 8x32; replay existing squares as needed for combinations.
  cells=[(16,16),(20,20),(24,24)] if h!=1 else [(10,10)]
  if h==F(1,2):cells.append((8,32))
  if h==F(1,5):cells += [(8,8),(10,10)]
  P=Problem(proof.lattices.square(z['coupling']),[tuple(p) for p in z['cluster']],triple=False);W,_=proof.exact_weights(P,dict(z,commutators=[]));halo=set(P.pts)|{q for p in P.pts for q in P.around(p)}
  for X,Y in cells:
   # All rotated local patches and their full interaction halo embed injectively.
   for op in P.lat.ops:
    image=[P.lat.act(op,p) for p in halo];assert len({(x%X,y%Y) for x,y in image})==len(halo)
   assert proof.torus_check(P,W,(X,Y))==X*Y
   print('MAG GEOMETRY',h,X,Y,'halo',len(halo),flush=True)
  z['cells']=cells;ok,b,sizes=proof.check(z,cells=True,verbose=True);assert ok;assert set(sizes)=={x*y for x,y in cells};out[h]=b;print('MAG PROVED',h,b,sizes,flush=True)
 return out

def edges(X,Y,axes):
 out=[]
 for ds in (((1,0),(0,1)),((1,1),(1,-1))):
  E=set()
  for x,y in product(range(X),range(Y)):
   for dx,dy in ds:
    u,v=x+dx,y+dy
    if (axes[0]=='O' and not 0<=u<X) or (axes[1]=='O' and not 0<=v<Y):continue
    a,b=(x,y),(u%X,v%Y);assert a!=b;E.add(tuple(sorted((a,b))))
  out.append(E)
 return out

def tile_check(X,Y,bc):
 if bc=="O":bc="OO"
 nx=1 if bc[0]=='P' else 2;ny=1 if bc[1]=='P' else 2;L1,L2=nx*X,ny*Y;E=edges(X,Y,bc);parent=edges(L1,L2,'PP');counts=[]
 for kind,(small,big) in enumerate(zip(E,parent)):
  internal=set()
  for a,b in product(range(nx),range(ny)):
   for (x,y),(u,v) in small:internal.add(tuple(sorted(((x+a*X,y+b*Y),(u+a*X,v+b*Y)))))
  assert len(internal)==len(small)*nx*ny and internal<=big
  for p,q in big-internal:assert (p[0]//X,p[1]//Y)!=(q[0]//X,q[1]//Y),(X,Y,bc,kind,p,q)
  counts.append((len(internal),len(big-internal)))
 print('TILE',X,Y,bc,'parent',L1,L2,'NN,NNN/internal,seam',counts,flush=True);return L1,L2,counts

def diag_cover(path):
 # Original local v2 square proof p contains pair weights and 29 disjoint pair-product gauges.
 z=json.load(open(path));q=z['q'];p=z['p'];c=z['c'];P=list(product(range(4),repeat=2));ix={xy:i for i,xy in enumerate(P)};perms=[]
 for sw,sx,sy in product((False,True),repeat=3):
  a=[]
  for x,y in P:
   if sw:x,y=y,x
   if sx:x=3-x
   if sy:y=3-y
   a.append(ix[x,y])
  perms.append(a)
 canon=lambda pp:tuple(sorted(tuple(sorted(x)) for x in pp));classes=defaultdict(list)
 for i,j in combinations(range(16),2):
  orb=min(tuple(sorted((a[i],a[j]))) for a in perms);di=tuple(sorted(abs(u-v) for u,v in zip(P[i],P[j])));classes[di,orb].append((i,j))
 keys=sorted(classes);assert len(keys)==21 and len(p)==len(keys)+len(z['forms'])
 # Validate geometry of every product gauge independently before translated sum.
 def shape(pp):
  out=[]
  for a in perms:
   xy=[P[a[i]] for pair in pp for i in pair];x0=min(x for x,y in xy);y0=min(y for x,y in xy);xy=[(x-x0,y-y0) for x,y in xy];out.append(canon([(xy[2*k],xy[2*k+1]) for k in range(len(pp))]))
  return min(out)
 local=Counter()
 for k,v in zip(keys,p):
  for pair in classes[k]:local[(pair,)]+=v
 for v,(ref,other) in zip(p[len(keys):],z['forms']):
  assert len({shape(pp) for pp in ref+other})==1
  for ls in (ref,other):
   S={canon(pp) for pp in ls};assert len(S)==len(ls)
   assert all(len({i for a in pp for i in a})==2*len(pp) for pp in ls)
   for a in perms:assert {canon([(a[i],a[j]) for i,j in pp]) for pp in ls}==S
  for pp in other:local[canon(pp)]+=v*len(ref)
  for pp in ref:local[canon(pp)]-=v*len(other)
 # Directly sum all translated actual diagonal embeddings, including both sublattices.
 # Canonical Pauli product terms are unordered pair-of-pairs on distinct sites.
 T=Counter();L=10
 for x,y in product(range(L),repeat=2):
  loc=[((x+u+v)%L,(y+u-v)%L) for u,v in P];assert len(set(loc))==16
  for pp,v in local.items():
   if v:T[canon([(loc[i],loc[j]) for i,j in pp])]+=v
 want={ (e,):12*q for e in edges(10,10,'PP')[1]};assert {k:v for k,v in T.items() if v}==want
 b=F(c,48*q);print('DIAGONAL PROVED GEOMETRY',len(want),'bonds','floor S.S/site',b,flush=True);return b

def main():
 pinned();floors=verify_mag();assert floors=={F(1,5):F(-620065,10**6),F(2,5):F(-551301,10**6),F(1,2):F(-528931,10**6),F(3,5):F(-526311,10**6),F(7,10):F(-564178,10**6),F(4,5):F(-627654,10**6),F(1):F(-768701,10**6)}
 floors[F(3,10)]=(floors[F(1,5)]+floors[F(2,5)])/2
 # Credited external-folded square source exact lower, pinned table from previous work.
 fold={}
 folded_path=Path(os.environ.get('FOLDED_TABLE',str(base/'qmbl_shastry_transfer_audit/square_transfer_sweep.csv')));assert hashlib.sha256(folded_path.read_bytes()).hexdigest()=='f49013edb63738ff907d1c4319c123af12b76aa91e681140187e2cda16de16e0'
 for r in csv.DictReader(open(folded_path)):
  if r['boundary']=='P' and int(r['n']) in (64,100):fold[int(r['n'])]=F(r['spin_per_site'])
 assert fold=={64:F(-35869650001587,52560331501550),100:F(-35709981201369,52677741361910)}
 diag_path=Path(os.environ.get('DIAGONAL_WITNESS',str(base/'qmbl_square_spin_bounds_v2/witness2.json')));assert hashlib.sha256(diag_path.read_bytes()).hexdigest()=='af888fd36c0fc017f9a4d7a07ef6b515953cec2b738991483abe723b5ebd0a55';d=diag_cover(diag_path);assert d==F(-1123447,1600000)
 rows=[];inp=json.load(open('inputs.json'))
 for r in sorted(inp['rows'],key=lambda x:x['id']):
  n=r['n'];bc=r['boundary'];h=F(str(r['params']['J2']));prev=None
  if bc in ('O','PO'):
   X,Y=(8,16) if bc=='PO' else (isqrt(n),isqrt(n));assert X*Y==n;parent=tile_check(X,Y,bc);lo=floors[h];method='MAG finite torus + twirled product tile'+(' + exact affine midpoint' if h==F(3,10) else '')
  elif bc=='P' and h==F(1,10):
   assert n in fold;lo=(fold[n]+floors[F(1,5)])/2;prev=F(-659987,10**6);method='credited external folded H(0) + MAG H(.2) exact midpoint'
  elif bc=='P' and h>1:
   assert n==100 and h in (F(6,5),F(3,2));lo=floors[F(1)]+(h-1)*d;prev=F(-457241,500000) if h==F(6,5) else F(-568093,500000);method='MAG H(1) + mapped original SQ16-4S-v2 diagonal square lower'
  else:raise ValueError(r)
  if prev is not None:assert lo>prev
  ex=r['best'].get('exact');v=r['best'].get('variational');e=ex or v
  rows.append({'id':r['id'],'n':n,'boundary':bc,'J2':str(h),'spin_per_site_lower':str(lo),'pauli_per_site_lower':str(4*lo),'pauli_total_lower':str(4*n*lo),'prior_registry_spin_per_site':str(prev) if prev is not None else '', 'improvement':str(lo-prev) if prev is not None else '', 'proof':method,'comparator_type':'exact' if ex else 'variational','comparator_total':e['energy'],'comparator_sigma':e['sigma'],'source_blob_sha':r['sha']});print('RESULT',r['id'],lo,float(lo),flush=True)
 assert len(rows)==22
 with open('bounds.csv','w') as f:wr=csv.DictWriter(f,list(rows[0]));wr.writeheader();wr.writerows(rows)
 print('TOTAL',len(rows),'new',sum(not r['prior_registry_spin_per_site'] for r in rows),'improved',sum(bool(r['prior_registry_spin_per_site']) for r in rows),flush=True)
if __name__=='__main__':main()
