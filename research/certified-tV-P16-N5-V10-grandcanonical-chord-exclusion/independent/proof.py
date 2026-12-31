from fractions import Fraction as F
import subprocess,json,hashlib
from pathlib import Path
repo='../qmbl-index-audit-20261229'
def blob(sha,name):
 raw=subprocess.check_output(['git','-C',repo,'cat-file','blob',sha]);assert hashlib.sha1(b'blob '+str(len(raw)).encode()+b'\0'+raw).hexdigest()==sha
 Path(name).write_bytes(raw);return raw
src='d5ff2ebe8f4a3e9a245d8536eb05fc0325fc3f7c'
a='8357cc61ca534160536991bddd32348f61e9b176';b='703621f79a1860d7014ad06de0b020a46aa882f0'
s=json.loads(blob(src,'source.json'));assert s['model']=='tV' and s['lattice']=='square' and s['n_sites']==16 and s['boundary']=='P' and s['params']=={'Nf':5,'V':10}
ch=json.loads(blob(a,'adjacent-result.json'));ne=json.loads(blob(b,'neutral-result.json'));assert ne['source']==src
blob('b2c0987871581a6da093f669fcae706eb6acad66','earlier-independent.md')
assert ch['results']['E4']['ticks']==[-6024374478504,-6024374478503]
assert ne['results']['ground']['ticks']==[-4052055274411,-4052055274410]
assert ch['results']['E6']['ticks']==[-1815449248229,-1815449248228]
Q=10**12
U4=F(ch['results']['E4']['ticks'][1],Q);L5=F(ne['results']['ground']['ticks'][0],Q);L6=F(ch['results']['E6']['ticks'][0],Q);U8=F(0)
assert F(ch['results']['E4']['U'])<=U4 and F(ne['results']['ground']['L'])>=L5 and F(ch['results']['E6']['L'])>=L6
# Literal 4x4 torus, row-major indexing, 16 +x and +y directed geometric
# bonds stored once as undirected; no seam omitted.
edges=set()
for y in range(4):
 for x in range(4):
  i=4*y+x
  for j in [4*y+(x+1)%4,4*((y+1)%4)+x]:
   e=tuple(sorted((i,j)));assert e not in edges;edges.add(e)
assert len(edges)==32
deg=[sum(i in e for e in edges)for i in range(16)];assert deg==[4]*16
eta=[(-1)**((i%4)+(i//4))for i in range(16)]
assert all(eta[i]*eta[j]==-1 for i,j in edges)
mask=sum(1<<i for i in range(16)if eta[i]==1);assert mask.bit_count()==8
assert all(not(mask>>i&1 and mask>>j&1)for i,j in edges)
# For number basis ket hopping maps to a distinct configuration, so
# kinetic expectation zero and all interaction occupied edges zero.
hops=sum(bool(mask>>i&1)!=bool(mask>>j&1)for i,j in edges)
assert hops==32
# Implement exact unitary PH on ordered Fock basis:
# U|S>=prod_{i in S} eta_i*(-1)^i |complement S>. Proof follows
# U|vac>=|full> and ordered annihilation highest index first.
full=(1<<16)-1
phasebits=sum(1<<i for i in range(16)if eta[i]*(-1)**i==-1)
def p(m):return (-1)**((m&phasebits).bit_count())
links=0
for m in range(1<<16):
 c=full^m;n=m.bit_count();assert c.bit_count()==16-n
 V=lambda v:10*sum((v>>i&1)&(v>>j&1) for i,j in edges)
 assert V(c)==V(m)+320-40*n
 for i,j in edges:
  if (m>>i&1)==(m>>j&1):continue
  between=((1<<j)-1)^((1<<(i+1))-1)
  sg=(-1)**((m&between).bit_count());sc=(-1)**((c&between).bit_count())
  t=m^(1<<i)^(1<<j);ct=c^(1<<i)^(1<<j);assert ct==full^t
  # U H_m = H_{c} U on each signed hopping matrix element.
  assert sg*p(t)==p(m)*sc
  links+=1
assert links==1048576
out={}
for N,L in [(5,L5),(6,L6)]:
 a=F(8-N,4);b=F(N-4,4);assert a+b==1 and a*4+b*8==N
 chord=a*U4+b*U8;gap=L-chord
 assert gap>0
 out[str(N)]=dict(weights=[str(a),str(b)],L=str(L),chord=str(chord),gap=str(gap),gapDisplay=float(gap),complement=16-N,competitors=[12,8])
assert F(out['5']['gap'])==F('0.46622558446625') and F(out['6']['gap'])==F('1.1967379910225')
out=dict(source=src,adjacent_blob=a if isinstance(a,str) else '8357cc61ca534160536991bddd32348f61e9b176',neutral_blob='703621f79a1860d7014ad06de0b020a46aa882f0',graph=dict(bonds=len(edges),checkerboard=mask,checkerboardOccupiedBonds=0,checkerboardDirectedHops=hops,PHFockStates=1<<16,PHHoppingLinks=links,seamEdges=sum(abs(i-j) in (3,12) for i,j in edges)),U4=str(U4),U8='0',corollary=out)
Path('proof.json').write_text(json.dumps(out,indent=2)+'\n');print(json.dumps(out,indent=2))
