import json,hashlib,zipfile,struct,ast,math,re
from fractions import Fraction as F
from pathlib import Path
from collections import Counter
pins={'source-O96.json':'30bad25b24cb34385f87f34906db5409bb7f895e','n7_U8.npz':'33613b440a566007bbd3064ff728f46cc6a4d86f','n7_U8.json':'1d8d732b0a6abe75129747d691f305c558ddd132','n7-breaker-checked.txt':'3d2b576fc65665fadf2462bcb152224f360c480c','w9_U8.npz':'250f4cdea4d1610493536d016c1481f92a38f192','w9_U8.json':'d761d60501bb329f47c228c13ef592daa567574d','w9-breaker-checked.txt':'86dbd8bdf336cd82f227e82c10f7359a3fb0bc48','parent-proof.py':'e20ccc37d4a5d2aadb1fdd253791c5c03126efc6','parent-floors.py':'2cb984fe47f88242856a7d9cbc984f51926c1eda','parent-shapes.py':'505a5c0a971a5fa8f5188e22cedaa73affd90381'}
for f,h in pins.items():
 p=Path(f);d=hashlib.sha1(f'blob {p.stat().st_size}\0'.encode())
 with p.open('rb') as r:
  for b in iter(lambda:r.read(1<<20),b''):d.update(b)
 assert d.hexdigest()==h,(f,d.hexdigest(),h)
a=json.loads(Path('source-O96.json').read_text())
assert (a['model'],a['lattice'],a['n_sites'],a['boundary'],a['params'],a['instance_id'])==('Hubbard','rectangular-6x16',96,'O',{'Nf':42,'U':8},'Hubbard/rectangular-6x16_96_O_42_8')
# Use actual archived parser, isolated from unused numerical dependencies.
f=next(n for n in ast.parse(Path('parent-shapes.py').read_text()).body if isinstance(n,ast.FunctionDef) and n.name=='parse')
env={'re':re};exec(compile(ast.Module(body=[f],type_ignores=[]),'parent-shapes.py','exec'),env)
parent=env['parse'](a['instance_id'])
assert parent==((12,32,False),168,8.,0.)
N=96;V=384;dens=F(84,96)
assert dens==F(336,384)==F(7,8)
# Literal graph and cover.
def graph(nx,ny,p):
 e=set()
 for x in range(nx):
  for y in range(ny):
   i=x*ny+y
   for dx,dy in ((1,0),(0,1)):
    u,v=x+dx,y+dy
    if not p and (u>=nx or v>=ny):continue
    j=(u%nx)*ny+(v%ny);z=tuple(sorted((i,j)))
    assert i!=j and z not in e;e.add(z)
 return e
def alternate(nx,ny,p):
 e=set()
 for i in range(nx*ny):
  for j in range(i+1,nx*ny):
   x,y=divmod(i,ny);u,v=divmod(j,ny);dx,dy=abs(x-u),abs(y-v)
   if p:dx=min(dx,nx-dx);dy=min(dy,ny-dy)
   if dx+dy==1:e.add((i,j))
 return e
op=graph(6,16,False);tor=graph(12,32,True)
assert alternate(6,16,False)==op and alternate(12,32,True)==tor
tile={};maps=[]
for tx in range(2):
 for ty in range(2):
  m={}
  for x in range(6):
   for y in range(16):
    j=(6*tx+x)*32+16*ty+y
    assert j not in tile;tile[j]=(tx,ty,x,y);m[x*16+y]=j
  maps.append(m)
assert len(tile)==384 and len(op)==170 and len(tor)==768
inside=set()
for m in maps:
 e={tuple(sorted((m[i],m[j]))) for i,j in op}
 assert not e&inside;inside|=e
cross=tor-inside
assert len(inside)==680 and inside<=tor and len(cross)==88
assert all(tile[i][:2]==tile[j][:2] for i,j in inside) and all(tile[i][:2]!=tile[j][:2] for i,j in cross)
perm=[m[v]+spin*384 for m in maps for spin in range(2) for v in range(96)]
assert sorted(perm)==list(range(768))
nmon=Counter()
for i,j in tor:
 for spin in range(2):
  for v,w in ((i,j),(j,i)):
   t,s=tile[v][:2],tile[w][:2]
   sig=Counter({(t,spin):1});sig[s,spin]-=1
   sig={k:v for k,v in sig.items() if v}
   if t==s:assert not sig;nmon['intra']+=1
   else:assert sorted(sig.values())==[-1,1] and len(sig)==2;nmon['cross']+=1
assert nmon=={'intra':2720,'cross':352}
# Bijection of CAR modes yields unitary wedge map; cross exact charge orthogonality; E_parent <= 4 E_open.
result={}
for name,box,breaker in [('n7_U8',7,'n7-breaker-checked.txt'),('w9_U8',9,'w9-breaker-checked.txt')]:
 # Read immutable stored generic certificate metadata only; no solving or loading any physical variational state.
 with zipfile.ZipFile(name+'.npz') as z:
  x=z.read('q.npy'); assert x[:8]==b'\x93NUMPY\x01\x00'
  h=struct.unpack('<H',x[8:10])[0]
  meta=ast.literal_eval(x[10:10+h].decode('ascii'))
  assert meta['shape']==() and meta['descr'].startswith('<U')
  q=json.loads(x[10+h:].decode('utf-32-le'))
 assert q['U']==8 and q['tp']==0 and F(q['density'])==dens and not q.get('side') and max(q['odd']+q['even'])==box
 j=json.loads(Path(name+'.json').read_text())
 assert j['U']==8 and j['tp']==0 and F(j['density'])==dens and not j.get('cell') and j['box']==box<=min(parent[0][:2])
 assert '12x32' in j['lost'] and j['lost']['12x32']>=0
 assert f'{name} value {j["value"]}' in Path(breaker).read_text()
 # Exact binary64 nextafter-directed values and fixed conservative debits.
 v=F.from_float(math.nextafter(j['value'],-math.inf))
 l=F.from_float(math.nextafter(j['lost']['12x32'],math.inf))
 mu=F.from_float(math.nextafter(abs(j['mu']),math.inf))
 assert v<=F.from_float(j['value']) and l>=F.from_float(j['lost']['12x32']) and mu>=abs(F.from_float(j['mu']))
 floor=v-l-mu/F(10**13)-F(1,10**12)
 T=floor*10**6//1; s=F(T,10**6)
 assert s<=floor<s+F(1,10**6)
 result[name]={'meta':q,'value':str(v),'loss12x32':str(l),'muAbs':str(mu),'guardedFloor':str(floor),'tick':T,'perSite':str(s),'virtualParentTotal':str(V*s),'O96Total':str(N*s)}
old=F(result['n7_U8']['perSite']);new=F(result['w9_U8']['perSite']);gain=new-old
assert gain>=F('.005')
out={'scope':a['instance_id'],'source_git':pins,'virtualParent':{'lattice':'12x32','boundary':'P','n_sites':384,'Nup':168,'Ndn':168,'t':1,'U':8,'density':'7/8','notCatalogueRow':True},'geometry':{'O_bonds':len(op),'P_bonds':len(tor),'inside':len(inside),'cross':len(cross),'onsites':len(tile),'spin_orbitals':len(perm),'directed_hop_monomials':dict(nmon)},'parents':result,'gainPerSite':str(gain),'gainTotal':str(gain*N),'materialPASS':True,'scopeProof':'inherited archived bounded-rounding SOS finite shape evidence; new exact product comparison only','new_eigensolve':False,'blind_state_or_output_access':False}
Path('RESULT.json').write_text(json.dumps(out,indent=2)+'\n')
Path('geometry.json').write_text(json.dumps({'maps':maps,'permutation':perm,'open':sorted(op),'torus':sorted(tor),'inside':sorted(inside),'cross':sorted(cross)},indent=2)+'\n')
print(json.dumps(out,indent=2))
