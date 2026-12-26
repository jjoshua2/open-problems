"""Exact geometry and storage conversion for 13 active ENT rows."""
import json,sys,math,hashlib,re,itertools
from pathlib import Path
from fractions import Fraction as F
HERE=Path(__file__).resolve().parent;sys.path.insert(0,str(HERE/'source'))
import check
def verify_torus(lat,cert,L,model,J=F(1)):
 # Canonical site labels (unit-cell coords, basis label).
 def can(p):
  t,i=lat.cell(p);return t[0]%L,t[1]%L,i
 S={(a,b,i) for a,b,i in itertools.product(range(L),range(L),range(len(lat.basis)))}
 def xyz(s):
  a,b,i=s;return tuple(lat.basis[i][k]+a*lat.T[0][k]+b*lat.T[1][k] for k in range(2))
 graph={}
 for s in S:
  p=xyz(s)
  for q,j in lat.around(p):
   k=frozenset((s,can(q)));assert len(k)==2
   if k in graph:assert graph[k]==j
   graph[k]=j
 # Independently define actual benchmark bond pattern in same coords.
 G={}
 for s in S:
  p=xyz(s)
  for dx,dy in itertools.product(range(-2,3),repeat=2):
   if dx==dy==0:continue
   q=p[0]+dx,p[1]+dy
   if lat.cell(q) is None:continue
   jj=F(0)
   if model=='honeycomb':
    r=dx*dx+dx*dy+dy*dy
    if r==1:jj=F(1)
    if r==3:jj=J
   elif model=='shuriken':
    r=dx*dx+dy*dy
    if r==2:jj=F(1)
    if r==4 and p[0]%2 and q[0]%2 and all((x+1)//4==(y+1)//4 for x,y in zip(p,q)):jj=F(1)
   else:
    r=dx*dx+dy*dy
    if r==1:jj=J
    if r==2:
     a,b=sorted((p,q))
     if a[0]%2==0 and a[1]%2==0 and b==(a[0]+1,a[1]+1):jj=F(1)
     if a[0]%2==1 and a[1]%2==0 and b==(a[0]+1,a[1]-1):jj=F(1)
   if jj:
    k=frozenset((s,can(q)));assert len(k)==2
    if k in G:assert G[k]==jj
    G[k]=jj
 assert G==graph
 # Check every point symmetry descends to actual torus and every edge.
 for op in lat.ops:
  f=lambda s:can(lat.act(op,xyz(s)))
  assert set(map(f,S))==S and {frozenset(map(f,k)):j for k,j in G.items()}==G
 # Source exact geometry verifies all overlaps and weighted class accounting;
 # independently ensure disjoint cluster and entropy partner in all orientations.
 for P,c in cert['clusters']:
  A=P[:-len(c)];good=[]
  for h in lat.reflections(c):
   pp=lat.whole(A,h)
   full=set(P)|set(pp)
   if len(full)!=len(P)+len(A):continue
   if all(len({can(lat.act(op,p)) for p in full})==len(full) for op in lat.ops):good.append(h)
  assert good
 return len(S),len(graph)
results={}
for p in HERE.glob('*.tightened.json'):results[p.name.removesuffix('.tightened.json')]=json.loads(p.read_text())
rows=[]
for old in json.loads((HERE/'registry_active_snapshot.json').read_text()):
 id=old['instance'];name=re.search(r'`([^`]+)`',old['proof_key'])[1];r=results[name]
 raw=(HERE/'official'/(id.replace('/','__')+'.json')).read_bytes();q=json.loads(raw);assert q['instance_id']==id
 V=q['n_sites'];cert=check.load(HERE/'source/certificates'/f'{name}.npz');lat,H,cells=check.geometry(cert);model=lat.name
 if 'honeycomb' in name:
  assert q['lattice']=='honeycomb-7x7' and V==98 and q['boundary']=='P' and '7 x 7 rhombic' in q['cluster']
  J=F(str(q['params'].get('J2',0)));assert cert['lattice']==('honeycomb:1/5' if J else 'honeycomb')
  L=7
 elif 'shuriken' in name:
  assert q['lattice']=='shuriken' and q['boundary']=='P' and q['params']=={}
  L=math.isqrt(V//6);assert 6*L*L==V
  J=F(1)
 else:
  assert q['model']=='ShastrySutherland' and q['lattice']=='square';J=F(str(q['params']['J']));assert q['params']['Jd']==1 and cert['lattice'].split(':')[0]=='shastry' and F(cert['lattice'].split(':')[1])==J
  L=math.isqrt(V)//2;assert 4*L*L==V
 if q['boundary']=='O':
  assert model=='shastry' and V==400 and 'corner sites carry no dimer' in q['cluster']
  # Actual setup B: shifted patch {0..19}×{1..20}; all four corners
  # have no diagonal dimer within patch. Tiling 2x2 repeats same orientation.
  P={(a,b) for a in range(20) for b in range(1,21)}
  D={frozenset((p,v)) for p in P for v,j in lat.around(p) if v in P and j==1}
  assert len(D)==180 and all(not any(p in e for e in D) for p in [(0,1),(0,20),(19,1),(19,20)])
  L*=2
 else: assert q['boundary']=='P' and V in [n for n,_ in r['cells']]
 n,m=verify_torus(lat,cert,L,model,J)
 assert n==V*(4 if q['boundary']=='O' else 1)
 floor=F(r['physical_lower']);oldv=F(old['physical_lower_exact'])
 rows.append(dict(instance=id,source_sha256=hashlib.sha256(raw).hexdigest(),source_git_blob=hashlib.sha1(b'blob '+str(len(raw)).encode()+b'\0'+raw).hexdigest(),certificate=name,physical_lower_exact=str(floor),storage_total_lower_exact=str(4*V*floor),previous_active_exact=str(oldv),difference=str(floor-oldv)))
 print(id,float(floor),float(floor-oldv),n,m,'PASS')
(HERE/'certified_rows.json').write_text(json.dumps(rows,indent=2)+'\n')
assert len(rows)==13
