from fractions import Fraction as F
from pathlib import Path
import json,hashlib
# Verified actual source archived with prior neutral proof.
p=Path('../tv_p16_v10_neutral_gap_precision_author/square_16_P_5_10.json')
raw=p.read_bytes()
assert hashlib.sha1(b'blob '+str(len(raw)).encode()+b'\0'+raw).hexdigest()=='d5ff2ebe8f4a3e9a245d8536eb05fc0325fc3f7c'
j=json.loads(raw)
assert j['model']=='tV' and j['lattice']=='square' and int(j['n_sites'])==16 and j['boundary']=='P' and j['params']=={'Nf':5,'V':10}
nodes=list(range(16))
# Row-major periodic square graph, distinct undirected edges.
edges=sorted({tuple(sorted((4*y+x,4*y+(x+1)%4))) for y in range(4) for x in range(4)}|{tuple(sorted((4*y+x,4*((y+1)%4)+x))) for y in range(4) for x in range(4)})
checker=[i for i in nodes if (i//4+i%4)%2==0]
assert len(edges)==32 and len(checker)==8
assert all((a in checker)!=(b in checker) for a,b in edges)
degree={i:sum(i in e for e in edges) for i in nodes}
assert set(degree.values())=={4}
# A single occupation ket is orthogonal to every nonzero one-particle hop;
# interaction zero by checkerboard independent set.
u={4:F('-6.024374478503'),8:F(0)}
lo={5:F('-4.052055274411'),6:F('-1.815449248229')}
gap={n:lo[n]-((8-n)*u[4]+(n-4)*u[8])/4 for n in lo}
assert gap=={5:F('0.46622558446625'),6:F('1.1967379910225')}
# Bipartite particle-hole sends n_i -> 1-n_i, preserves kinetic since opposite parity on each bond
# and CAR anti-commutation for distinct sites. Interaction transforms to W+32-4N.
# H transforms to H + 320 - 40N, yielding E_(16-N)=E_N+320-40N,
# E_(16-N)-mu(16-N)=E_N-(40-mu)N+320-16mu, so all-mu exclusion transfers.
print(json.dumps({'source_git_blob':'d5ff2ebe8f4a3e9a245d8536eb05fc0325fc3f7c','graph_edges':edges,'checkerboard':checker,'degree':4,'previous_proofs':['76c500d1f1957a140ab912b3ad4b5f243359fb8a','6d3174d554bc359b7dc6c14c4f6270aab0f84837'],'N8_upper':'0','exact_margin':{str(n):str(x) for n,x in gap.items()},'particle_hole_excluded':[10,11],'finite_excluded':[5,6,10,11]},indent=2))
