"""python3 -B independent_lower.py PATCH.TXT INDEX [PRECLAIM_LOWER_CSV]"""
import csv, hashlib, io, json, sys, tarfile
from collections import Counter
from fractions import Fraction as Q
from itertools import combinations, product
from pathlib import Path
if not __debug__:
    raise RuntimeError("run with assertions")
patch, index = map(Path, sys.argv[1:3])
archive = index / "research/certified-Spin114-fixed-product-dimer-uppers"
sha = lambda b: hashlib.sha256(b).hexdigest()
archive_bytes = b''.join((archive/f'proof.tar.gz.part-{i:02}').read_bytes() for i in range(13))
assert sha(archive_bytes) == '932a305871024055bb6658bdfc5b00c2fbe5d5943e259706b76d35d08e8d0cf7'
rows = (archive / 'ROWS.csv').read_bytes()
assert sha(rows) == '3aa4f13f9ea81a60346a97bb9cbdef858bc5dc8d617e883107133c78bea1b540'
rows = [z for z in csv.DictReader(io.StringIO(rows.decode())) if
        z['instance'].startswith(('Heisenberg/rectangular-', 'Heisenberg/square_'))]
assert len(rows) == len(set(r['instance'] for r in rows)) == 14
donor = {4:Q(-44913932833723,64000000000000),8:Q(-676490113507,10**12),10:Q(-16875532787,25000000000)}
doc = index / 'research/certified-square-heisenberg-finite-path/finite_manifest.md'
assert sha(doc.read_bytes()) == '9b6c073367c3e51b9e018acfb1c9933705eed6e6729f6ac97c021a70071ae245'
items,_ = json.JSONDecoder().raw_decode('[\n'+doc.read_text().split('\n[\n',1)[1])
assert [r['L'] for r in items]==[24,48,72,96]
for item in items:
    m = item['L']
    donor[m] = Q(item['lower'])
    assert 4*m*m*donor[m]==Q(item['storage_total'])
    assert donor[m]==Q((Q(item['exact'])*10**9)//1,10**9)
    assert item['instance']==item['official']['instance']==f'Heisenberg/square_{m*m}_P'
if len(sys.argv) == 4:
    with open(sys.argv[3], newline='') as f:
        ledger = {z['instance']:z for z in csv.DictReader(f)}
    for z in rows:
        prior = ledger[z['instance']]
        assert Q(prior['physical_lower_exact']) == Q(z['lower_SS_site'])
        assert Q(prior['storage_total_lower_exact']) == Q(z['lower_raw_Pauli_total'])
        assert prior['proof_key'] == 'SPIN118-LOCAL-COVER'
    for m,e in donor.items():
        source=ledger[f'Heisenberg/square_{m*m}_P']
        if m>=24:
            assert source['proof_key']=='HEIS-FINITE-PATH4'
        assert e==Q(source['physical_lower_exact'])
        assert 4*m*m*e==Q(source['storage_total_lower_exact'])

# Determine weights from the distances of the midpoint from the patch axes.
data = patch.read_bytes()
header,*values = data.splitlines()
a,b,c,d,L = map(int,header.split())
assert min(a,b,c,d)>0
sites = list(product(range(4),repeat=2))
local = {}
for i,j in combinations(range(16),2):
    x,y = sites[i]
    u,v = sites[j]
    if abs(x-u)+abs(y-v)!=1:
        continue
    sig = tuple(sorted((abs(x+u-3),abs(y+v-3))))
    local[i,j] = {(2,3):a,(0,3):b,(1,2):c,(0,1):d}[sig]
W = 4*a+2*b+4*c+2*d
assert len(local)==24 and sum(local.values())==2*W
assert sum(v for (i,j),v in local.items() if j-i==4)==W

# Apply 2 Swap - I in the original basis to the signed vector.
masks = sorted(sum(1<<i for i in subset) for subset in combinations(range(16),8))
black = sum(1<<k for k,(i,j) in enumerate(sites) if (i+j)%2==0)
q = dict(zip(masks,map(int,values),strict=True))
assert len(q)==12870 and min(q.values())>0
psi = {m:v*(-1)**((m&black).bit_count()) for m,v in q.items()}
image = {m:-2*W*v for m,v in psi.items()}
for (i,j),w in local.items():
    for m,v in psi.items():
        diff = ((m>>i)^(m>>j)) & 1
        image[m ^ (diff<<i) ^ (diff<<j)] += 2*w*v
ratio,mask = min((Q(image[m],psi[m]),m) for m in psi)
scale = 10**10
assert L == (ratio*scale)//1
print('patch_sha256',sha(data),'W',W,'minimum_mask',mask,'minimum_ratio',ratio,'L',L)

def bond(i,j):
    assert i!=j
    return (i,j) if i<j else (j,i)

def cover(coords,vertex,full):
    covered = Counter()
    for x,y in coords:
        tile = [vertex(x+i,y+j) for i,j in sites]
        assert len(set(tile))==16
        for (i,j),w in local.items():
            covered[bond(tile[i],tile[j])] += w
    assert len(full)==2*len(coords) and set(covered)==full and set(covered.values())=={W}

def verify_graph(z,g):
    n = int(z['N'])
    geometry = g['geometry']
    if geometry['kind']=='square':
        periods = {38:[[1,7],[-5,3]],40:[[6,2],[-2,6]]}[n]
        assert geometry['periods']==periods and z['instance']==f'Heisenberg/square_{n}_P'
        (r,s),(t,u) = periods
        assert r*u-s*t==n
        def key(x,y):
            return ((u*x-t*y)%n,(r*y-s*x)%n)
        missing = m = 0
    else:
        width,length = map(int,z['instance'].split('-')[1].split('_')[0].split('x'))
        assert geometry==dict(kind='rectangle',width=width,length=length,
                              boundary=z['instance'].split('_')[-1])
        assert n==width*length and width%2==length%2==0
        assert (width,length)==(6,8) or length==2*width
        def key(x,y):
            return (x%width,y%length)
        missing = width if geometry['boundary']=='PO' else 0
        m = max(k for k in donor if k<=min(width,length))
    keys = [key(*p) for p in g['coords']]
    assert len(keys)==len(set(keys))==n and keys==sorted(keys)
    assert keys==list(map(tuple,g['keys']))
    lookup = {k:i for i,k in enumerate(keys)}
    def vertex(x,y):
        return lookup[key(x,y)]
    full,seam = set(),set()
    for i,(x,y) in enumerate(g['coords']):
        full.add(bond(i,vertex(x+1,y)))
        horizontal = bond(i,vertex(x,y+1))
        full.add(horizontal)
        if missing and y==length-1:
            seam.add(horizontal)
    assert len(full)==2*n and len(seam)==missing and len(full-seam)==int(z['edges'])
    assert g['edges']=={'NN':[list(e) for e in sorted(full-seam)]}
    payload = dict(keys=keys,edges=[('NN',i,j,1,1) for i,j in sorted(full-seam)])
    assert sha(json.dumps(payload,sort_keys=True,separators=(',',':')).encode())==z['graph_sha256']
    cover(g['coords'],vertex,full)
    color = [(x+y)%2 for x,y in g['coords']]
    assert all(color[i]!=color[j] for i,j in full)
    if missing:
        # A perfect matching and a connected spanning subgraph, plus double closure.
        assert g['coords']==[list(p) for p in product(range(width),range(length))]
        opened = full-seam
        assert all((i,i+1) in opened for i in range(0,n,2))
        assert all((i,i+1) in opened for i in range(n-1) if (i+1)%length)
        assert all((i,i+length) in opened for i in range(0,n-length,length))
        def double(x,y):
            copy,col = divmod(y%(2*length),length)
            return copy*n+vertex(x,col)
        doubled = opened | {(i+n,j+n) for i,j in opened}
        for i,j in seam:
            doubled.update({(i,j+n),(j,i+n)})
        cover(list(product(range(width),range(2*length))),double,doubled)
    return missing,m

with tarfile.open(fileobj=io.BytesIO(archive_bytes),mode='r:gz') as tf:
    def read(filename):
        return tf.extractfile('Spin114-600-pinclosure-actual-20270101/A/inputs/'+filename).read()
    ids = {r['instance'] for r in rows}
    sources = [g for g in map(json.loads,read('GRAPH-A.jsonl').splitlines()) if g.get('id') in ids]
    assert len(sources)==14
    byname = {g['id']:g for g in sources}
    print('instance,N,edges,closure,prior_raw,penalized_raw,closed_raw,donor_side,chosen_raw,gain_raw,chosen_site')
    for z in rows:
        name = z['instance']
        n = int(z['N'])
        src = byname[name]
        data = read('official-main/'+name+'.json')
        assert data==read('official-pin/'+name+'.json')
        blob = hashlib.sha1(b'blob '+str(len(data)).encode()+b'\0'+data).hexdigest()
        assert blob==z['official_git_blob']==src['source_sha']
        meta = json.loads(data)
        assert meta['instance_id']==name and meta['params']=={} and meta['n_sites']==src['N']==n
        assert meta['model']==src['model']=='Heisenberg' and src['J']=={'NN':'1'}
        assert meta['boundary']==src['boundary']==name.split('_')[-1]
        assert meta['lattice']==name.split('/')[1].split('_')[0]
        missing,m = verify_graph(z,src['graph'])
        old = Q(z['lower_raw_Pauli_total'])
        assert old==4*n*Q(z['lower_SS_site'])==-3*n+missing
        closed = Q(n*L,scale*W)
        low = closed-missing
        chosen = max(closed,4*n*donor[m]) if m else closed
        assert chosen>old
        print(name,n,z['edges'],missing,old,low,closed,m,chosen,chosen-old,chosen/(4*n),sep=',')
