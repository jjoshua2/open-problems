"""python3 -B square_supplement.py INDEX PRECLAIM_LOWER_CSV METADATA_DIRECTORY"""
import csv, hashlib, json, sys
from fractions import Fraction as Q
from pathlib import Path

if not __debug__:
    raise RuntimeError("requires assertions")
index,baseline,inputs = map(Path,sys.argv[1:])
with baseline.open(newline='') as f:
    ledger = {row['instance']:row for row in csv.DictReader(f)}
doc = index / 'research/certified-square-heisenberg-finite-path/finite_manifest.md'
assert hashlib.sha256(doc.read_bytes()).hexdigest()=='9b6c073367c3e51b9e018acfb1c9933705eed6e6729f6ac97c021a70071ae245'
items,_ = json.JSONDecoder().raw_decode('[\n'+doc.read_text().split('\n[\n',1)[1])
assert [r['L'] for r in items]==[24,48,72,96]
pin = index / 'verifier'
assert (pin/'REVISION').read_text().strip()=='70050a3a46e3ebc29f66d124198810e6b360d11e'
sys.path.insert(0,str(pin))
from qrec_verify import hamiltonians, instance

def square(L,proof,metadata=None):
    n = L*L
    name = f'Heisenberg/square_{n}_P'
    row = ledger[name]
    assert row['proof_key']==proof
    lower = Q(row['physical_lower_exact'])
    assert 4*n*lower==Q(row['storage_total_lower_exact'])
    inst = dict(model='Heisenberg',lattice='square',boundary='P',n_sites=n,instance_id=name,params={})
    if metadata is not None:
        assert metadata==inst
    assert instance.per_site_divisor(inst)==4*n
    size,nn,_ = hamiltonians.square_cluster(inst)
    assert size==n and len(nn)==2*n and all(w==1 for i,j,w in nn)
    # Unordered edges on cycles formed independently along rows and columns.
    expected = set()
    for x in range(L):
        for cycle in (list(range(x*L,(x+1)*L)),list(range(x,n,L))):
            expected.update(tuple(sorted(p)) for p in zip(cycle,cycle[1:]+cycle[:1]))
    assert len(expected)==2*n and expected=={tuple(sorted((u,v))) for u,v,w in nn}
    return lower

sources = {4:square(4,'SQ16-MARSHALL-POSITIVE-EXACT-BRACKET')}
for r in items:
    L = r['L']
    p = square(L,'HEIS-FINITE-PATH4')
    j = r['official']
    assert j['instance']==r['instance']==f'Heisenberg/square_{L*L}_P'
    assert j['params']=={} and j['lattice']=='square' and j['boundary']=='P' and j['n']==L*L
    assert Q(r['storage_total'])==4*L*L*p
    assert p==Q(r['lower'])==Q((Q(r['exact'])*10**9)//1,10**9)
    sources[L] = p

print('instance,source_blob,edges,donor_side,prior_site,chosen_site,gain_site,chosen_raw')
for L in (6,26,28,30,32,36,40,44,52,56,60,64,80,88):
    n = L*L
    receipt = json.loads((inputs/f'square_{n}_P.json').read_bytes())
    assert receipt['ref']=='05ae8fd7ab5a4e4baf336d4f658590397ecec1fc'
    assert len(receipt['sha'])==40 and int(receipt['sha'],16)>0
    old = square(L,'SQ16-4S-v2' if L==6 else 'SOS-W-STRICT70',receipt['meta'])
    best = max(p for m,p in sources.items() if m<=L)
    m = min(k for k in sources if k<=L and sources[k]==best)
    assert L%2==0 and m%2==0 and L>=m>=4 and best>old
    print(receipt['meta']['instance_id'],receipt['sha'],2*n,m,old,best,best-old,4*n*best,sep=',')
