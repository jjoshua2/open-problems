"""Independent coordinator check using the B graph stream and swap differences."""
import sys,base64,csv,gzip,hashlib,io,json,tarfile
from collections import Counter
from fractions import Fraction as F
from functools import cache
from itertools import product
from pathlib import Path
assert __debug__
base=Path(__file__).resolve().parent
root=base.parent
spin=root/'certified-Spin114-fixed-product-dimer-uppers'
def tab(path):
    return {r['instance']:r for r in csv.DictReader(path.read_text().splitlines())}
old=tab(spin/'ROWS.csv')
upper=tab(base/'upper/results.csv')
depth=tab(base/'upper/depth.csv')
peer={r['instance']:r for r in csv.DictReader((base/'lower/lower-replay.txt').read_text().splitlines()[1:16])}
w=json.loads(gzip.decompress(base64.b64decode((base/'upper/witness.json.gz.b64').read_bytes())))
assert len(peer)==14 and peer.keys()==upper.keys()==depth.keys()==w['blocks'].keys()
archive=b''.join(p.read_bytes() for p in sorted(spin.glob('proof.tar.gz.part-*')))
assert hashlib.sha256(archive).hexdigest()=='932a305871024055bb6658bdfc5b00c2fbe5d5943e259706b76d35d08e8d0cf7'
with tarfile.open(fileobj=io.BytesIO(archive)) as t:
    graphs={}
    pre='Spin114-600-pinclosure-actual-20270101/'
    for line in t.extractfile(pre+'B/inputs/GRAPH-B.jsonl'):
        g=json.loads(line)
        if "spec" not in g:continue
        name=g['spec']['id']
        if name not in upper:continue
        assert g['spec']['literal_J']=={'NN':'1'}
        bonds,*extra=g["proof"]["edges"]
        assert g["spec"]["J"]==["1"]+["0"]*len(extra)
        assert g['spec']['source_git_blob']==old[name]['official_git_blob']
        data=json.load(t.extractfile(pre+'A/inputs/official-main/'+name+'.json'),parse_float=F)
        assert data['instance_id']==name and data['model']=='Heisenberg'
        graphs[name]=(g['proof']['site_keys'],bonds,data)
assert graphs.keys()==upper.keys()

@cache
def block(label,n):
    v=w['vectors'][label]
    assert all(type(x)==int for x in v)
    masks=[i for i in range(1<<n) if 2*i.bit_count()==n]
    q=dict(zip(masks,v,strict=True))
    norm=sum(x*x for x in v)
    assert norm>0
    z=[1-2*F(sum(x*x for m,x in q.items() if m>>i&1),norm) for i in range(n)]
    return q,z,norm
@cache
def bond(label,n,i,j):
    q,z,norm=block(label,n)
    return 1-2*F(sum((x-q[m^(1<<i)^(1<<j)])**2
                       for m,x in q.items() if (m>>i&1) and not (m>>j&1)),norm)

c={3:F(8,15),4:F(1,3)}
def rate(d,u,e,v):
    slope=F(d,u)+F(e,v)-2
    x=min(1,F(2,slope))
    return 2*x-slope*x*x/2
for i,j,k in product([3,4],repeat=3):
    assert rate(i,1,j,1)<=F(1,2*i-2)+F(1,2*j-2)<=c[i]+c[j]
    assert rate(i,1,j,2)+rate(j,2,k,1)<=c[i]+c[j]+c[k]

# Full-mask Marshall action on the tapered patch.
a,b,c0,d,L,*q=map(int,(base/'lower/patch.txt').read_text().split())
assert (a,b,c0,d)==(53,86,523,1000)
grid=[[a,b,a],[c0,d,c0],[c0,d,c0],[a,b,a]]
edges=[(4*r+j,4*r+j+1,t) for r,row in enumerate(grid) for j,t in enumerate(row)]
W=sum(x[2] for x in edges)
edges+=[(4*(i%4)+i//4,4*(j%4)+j//4,t) for i,j,t in edges]
v=dict(zip([x for x in range(65536) if x.bit_count()==8],q,strict=True))
assert min(q)>0 and W==4476
def action(x):
    h=2*W*v[x]
    for i,j,t in edges:
        if ((x>>i)^(x>>j))&1:
            h-=2*t*(v[x]+v[x^(1<<i)^(1<<j)])
    return h
assert min(action(x)*10**10//v[x] for x in v)==L
patch=F(L,4*W*10**10)
donor={4:F(-44913932833723,64000000000000),24:F(-673614403,10**9),48:F(-673599901,10**9)}
sos=(root/'sosw-rpc-strict-replay19/qmbl_sosw_strict_full19.tar.gz').read_bytes()
assert hashlib.sha256(sos).hexdigest()=='3eea6c58e9b6a77d60d4a24854a1573dceea4105747efbfb5b5b62ec45ad9954'
with tarfile.open(fileobj=io.BytesIO(sos)) as t:
    for r in json.load(t.extractfile('qmbl_sosw_strict_full19/direct_strict19.json')):
        if r['J2']=='0': donor[int(r['side'])]=F(r['lower_exact'])
assert set(donor)=={4,8,10,24,48}
writer=csv.writer(sys.stdout,lineterminator='\n')
writer.writerow('instance source site_lower raw_lower site_upper raw_upper depth_margin_site avg_concurrence_lower trial_minus_reference'.split())
for name in sorted(upper):
    keys,pairs,data=graphs[name]
    N=len(keys)
    M=len(pairs)
    assert N==int(old[name]['N'])==data['n_sites'] and M==int(old[name]['edges'])
    literal=set(tuple(sorted(ab)) for ab in pairs)
    assert len(literal)==M
    if '/rectangular-' in name:
        x,y=map(int,name.split('-')[1].split('_')[0].split('x'))
        assert N==x*y and keys==[[i,j] for i in range(x) for j in range(y)]
        assert x%2==y%2==0
        expect={tuple(sorted((i, (i+y)%N))) for i in range(N)}
        expect.update(tuple(sorted((i,i-i%y+(i+1)%y))) for i in range(N)
                      if i%y<y-1 or name.endswith('_P'))
        assert expect==literal
        side=max(s for s in donor if s<=min(x,y))
        low,source=donor[side],'P'+str(side*side)
    else:
        loc={tuple(k):j for j,k in enumerate(keys)}
        assert len(loc)==N
        u,t=[tuple(keys[v0]) for i,v0 in sorted(literal) if i==0][:2]
        count=Counter()
        for key in keys:
            ids=[loc[tuple((key[l]+(r//4)*u[l]+(r%4)*t[l])%N for l in (0,1))] for r in range(16)]
            assert len(set(ids))==16
            for i,j,m in edges:count[tuple(sorted((ids[i],ids[j])))]+=m
        assert set(count)==literal and set(count.values())=={W}
        low,source=patch,'weighted'
    assert low==F(peer[name]['chosen_site']) and 4*N*low==F(peer[name]['chosen_raw'])>F(old[name]['lower_raw_Pauli_total'])
    owner={}
    for b0,(label,sites) in enumerate(w['blocks'][name]):
        for p,i in enumerate(sites):
            assert i not in owner
            owner[i]=(b0,label,len(sites),p)
    assert set(owner)==set(range(N))
    total=F()
    for i,j in literal:
        u,s,n,r=owner[i]
        t,g,m,l=owner[j]
        total+=bond(s,n,r,l) if u==t else block(s,n)[1][r]*block(g,m)[1][l]
    ds=Counter(i for p in literal for i in p)
    assert set(ds.values())<={3,4}
    three=-M-sum(c[x] for x in ds.values())
    two=-M-sum(F(1,2*x-2) for x in ds.values())
    assert [three,two]==[F(depth[name][k]) for k in ['three_floor','two_floor']]
    assert 4*N*low<=total<three<two<=-M-F(N*N,4*M-2*N)==F(upper[name]['dimer_raw'])<-M==F(old[name]['upper_raw_Pauli_total'])
    assert total==F(upper[name]['raw_upper'])==4*N*F(upper[name]['site_upper'])
    assert (three-total)/(4*N)==F(depth[name]['three_gap_site'])
    best=min(r['energy'] for r in data['rows'] if r['bound_type'] in ['variational','exact'])
    assert total>best
    writer.writerow([name,source,low,4*N*low,total/(4*N),total,(three-total)/(4*N),-total/(3*M),float(total-best)])
