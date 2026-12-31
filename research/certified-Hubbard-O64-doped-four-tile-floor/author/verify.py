import hashlib,json,csv
from pathlib import Path
from fractions import Fraction as F
from collections import Counter
# Authenticate source and parent evidence; use hashes from immutable catalogue/proof trees.
pins={'source-O64.json':'28a28c9b64467af47a3dd0e18316d8185c968079','source-P256.json':'46c8defb63603161cd075c996fcfe8e5b0c0a045','w9_U8.npz':'250f4cdea4d1610493536d016c1481f92a38f192','w9_U8.json':'d761d60501bb329f47c228c13ef592daa567574d','w9-breaker-checked.txt':'86dbd8bdf336cd82f227e82c10f7359a3fb0bc48','mid_U8_n0875.npz':'3b92bffe6d052ca2365e9f48303bd8c8300df23b','fsos-floors.csv':'552733018e060e935134287b1716ff9c67f2935d','fsos-breaker-REPORT.md':'9fa32780a40f47dae6f5e8e24a01b3440dea8f49'}
for f,h in pins.items():
 p=Path(f);d=hashlib.sha1(f'blob {p.stat().st_size}\0'.encode())
 with p.open('rb') as r:
  for b in iter(lambda:r.read(1<<20),b''):d.update(b)
 assert d.hexdigest()==h,(f,d.hexdigest(),h)
a=json.loads(Path('source-O64.json').read_text());b=json.loads(Path('source-P256.json').read_text())
assert (a['model'],a['lattice'],a['n_sites'],a['boundary'],a['params'],a['instance_id'])==('Hubbard','square',64,'O',{'Nf':28,'U':8},'Hubbard/square_64_O_28_8')
assert (b['model'],b['lattice'],b['n_sites'],b['boundary'],b['params'],b['instance_id'])==('Hubbard','square',256,'P',{'Nf':112,'U':8},'Hubbard/square_256_P_112_8')
assert 4*a['n_sites']==b['n_sites'] and 4*a['params']['Nf']==b['params']['Nf']
assert F(2*a['params']['Nf'],a['n_sites'])==F(2*b['params']['Nf'],b['n_sites'])==F(7,8)
def graph(n,periodic):
 out=set()
 for x in range(n):
  for y in range(n):
   v=x*n+y
   for dx,dy in ((1,0),(0,1)):
    u,z=x+dx,y+dy
    if not periodic and (u>=n or z>=n):continue
    w=(u%n)*n+(z%n)
    e=tuple(sorted((v,w)));assert v!=w and e not in out
    out.add(e)
 return out
op=graph(8,False);tor=graph(16,True)
# Four independent offsets and literal graph split.
tile={};tilemaps=[]
for tx,ty in [(0,0),(0,1),(1,0),(1,1)]:
 m={}
 for x in range(8):
  for y in range(8):
   v=(8*tx+x)*16+8*ty+y
   assert v not in tile
   tile[v]=(tx,ty,x,y);m[x*8+y]=v
 tilemaps.append(m)
assert len(tile)==256 and len(op)==112 and len(tor)==512
intra=set()
for m in tilemaps:
 es={tuple(sorted((m[i],m[j]))) for i,j in op};assert not es&intra
 intra|=es
assert len(intra)==4*len(op) and intra<=tor
cross=tor-intra
assert all(tile[i][:2]==tile[j][:2] for i,j in intra)
assert len(cross)==64 and all(tile[i][:2]!=tile[j][:2] for i,j in cross)
# Independently enumerate unordered pairs via Manhattan metric and periodic shortest coordinate.
def alternate(n,p):
 es=set()
 for i in range(n*n):
  for j in range(i+1,n*n):
   x,y=divmod(i,n);u,v=divmod(j,n);dx,dy=abs(x-u),abs(y-v)
   if p:dx,dy=min(dx,n-dx),min(dy,n-dy)
   if dx+dy==1:es.add((i,j))
 return es
assert alternate(8,False)==op and alternate(16,True)==tor
# Global wedge orbital permutation from tile-major, spin-major within tile to global spin-major physical site.
permutation=[m[v]+spin*256 for m in tilemaps for spin in (0,1) for v in range(64)]
assert len(permutation)==len(set(permutation))==512 and set(permutation)==set(range(512))
# Hopping monomials have exact charge-transfer signatures per tile and spin.
cross_signatures=Counter();intra_signatures=Counter()
for i,j in tor:
 for spin in range(2):
  for v,w in ((i,j),(j,i)):
   t,s=tile[v][:2],tile[w][:2]
   sig=Counter({(t,spin):1});sig[s,spin]-=1
   sig={k:v for k,v in sig.items() if v}
   if t==s:assert not sig;intra_signatures[spin]+=1
   else:assert sorted(sig.values())==[-1,1] and len(sig)==2;cross_signatures[spin]+=1
assert list(intra_signatures.values())==[896,896] and list(cross_signatures.values())==[128,128]
# Each intertile term maps out of exact tile spin charges, so product expectation vanishes.
# Intra-tile terms are invariant under global wedge permutation of orbitals, preserving CAR.
# Local U n_up n_dn diagonal and disjoint tile ownership; all 256 terms counted once.
w=json.loads(Path('w9_U8.json').read_text(),parse_float=F)
assert w['U']==8 and w['tp']==0 and w['density']==F(7,8) and w['box']==9 and '16x16' in w['lost']
assert 'w9_U8 value -0.8155145066374064' in Path('w9-breaker-checked.txt').read_text()
old=[r for r in csv.DictReader(Path('fsos-floors.csv').read_text().splitlines()) if r['instance']==b['instance_id']]
assert len(old)==1 and old[0]['certificates']=='mid_U8_n0875' and F(old[0]['floor'])==F('-.862557')
reg=Path('parent-registry-rows.txt').read_text()
assert '| -0.815515 t | -208.77184 | HUB-RANGE-2 `w9_U8` | ready |' in reg
assert '| -0.862557 t | -220.814592 | FSOS-W `mid_U8_n0875` | ready |' in reg
# Do not tighten registered parent or use withdrawn rows. Parent PSD evidence is inherited.
Pnew=F('-208.77184');Pold=F('-220.814592')
assert Pnew/256==F('-.815515') and Pold/256==F('-.862557')
assert Pnew/256<=w['value']-w['lost']['16x16']
Onew=Pnew/4;Oold=Pold/4
g=Onew-Oold;gs=g/64
assert gs>=F('.005')
reprf=lambda q:{'fraction':str(q),'decimal':format(float(q),'.16g')}
out={'source_git':pins,'scope':a['instance_id'],'parent':b['instance_id'],'geometry':{'O_bonds':len(op),'P_bonds':len(tor),'intra_bonds':len(intra),'cross_bonds':len(cross),'onsite_O':64,'onsite_P':256,'directed_hop_monomials_intra':sum(intra_signatures.values()),'directed_hop_monomials_cross':sum(cross_signatures.values()),'tile_particle_counts':[[28,28]]*4,'global_particle_counts':[112,112]},'P_new':reprf(Pnew),'P_old':reprf(Pold),'O_new':reprf(Onew),'O_old':reprf(Oold),'O_new_per_site':reprf(Onew/64),'O_old_per_site':reprf(Oold/64),'gain_total':reprf(g),'gain_site':reprf(gs),'gate':'.005 t/site','material_PASS':True,'parent_proof_status':'inherited bounded-rounding SOS; not newly independently re-proved','wavefunction_loaded':False,'new_solve':False}
Path('RESULT.json').write_text(json.dumps(out,indent=2)+'\n')
Path('geometry.json').write_text(json.dumps({'tilemaps':tilemaps,'orbital_permutation':permutation,'O_edges':sorted(op),'P_edges':sorted(tor),'intra_edges':sorted(intra),'cross_edges':sorted(cross)},indent=2)+'\n')
print(json.dumps(out,indent=2))
