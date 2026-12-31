import hashlib, io, itertools, json, math, pathlib, re, struct, subprocess, zipfile
from fractions import Fraction as F
R=pathlib.Path(__file__).resolve().parents[1]
source=R/'Hubbard-O64-doped-design/source-repo'; index=R/'qmbl-index-morning'
evidence={}
def git(repo,*args): return subprocess.check_output(['git','-C',str(repo),*args])
def obj(repo,ref,path,key):
    assert len(key)==40 and git(repo,'rev-parse',ref+':'+path).decode().strip()==key
    raw=git(repo,'cat-file','blob',key)
    assert hashlib.sha1(b'blob '+str(len(raw)).encode()+b'\0'+raw).hexdigest()==key
    evidence[key]=hashlib.sha256(raw).hexdigest()
    return raw
# Decode scalar UTF32 q.npy by NPY format; check double lam0 and metadata without NumPy.
def npload(raw,name):
    z=zipfile.ZipFile(io.BytesIO(raw))
    b=z.read(name); assert b[:8]==b'\x93NUMPY\x01\x00'
    n=int.from_bytes(b[8:10],'little')
    return b[10:10+n].decode(),b[10+n:]
def qmeta(raw):
    hdr,body=npload(raw,'q.npy')
    assert "'descr': '<U" in hdr and "'shape': ()" in hdr
    return json.loads(body.decode('utf-32le'))
def lam0(raw):
    hdr,body=npload(raw,'lam.npy')
    assert "'descr': '<f8'" in hdr and len(body)>=8
    return struct.unpack('<d',body[:8])[0]
def adj(x,up):
    assert math.isfinite(x) and x!=0
    i=struct.unpack('>Q',struct.pack('>d',x))[0]
    step=1 if (x>0)==up else -1
    y=struct.unpack('>d',struct.pack('>Q',i+step))[0]
    assert math.isfinite(y) and ((y>x) if up else (y<x))
    return F.from_float(y)
def fracstr(x): return str(x)
ID='Hubbard/rectangular-6x16_96_O_42_8'
j=json.loads(obj(source,'f98923b811e2e8b76bb8ffd1bcebd13217828984','data/'+ID+'.json','30bad25b24cb34385f87f34906db5409bb7f895e'))
assert (j['model'],j['lattice'],j['n_sites'],j['boundary'],j['params'],j['instance_id'])==('Hubbard','rectangular-6x16',96,'O',{'Nf':42,'U':8},ID)
assert 'OBC' in j['rows'][0]['verified']['note'] and "t' = 0" in j['rows'][0]['verified']['note']
pin='b7f08652a901a381ad55690a670dc566bc49cf92'
base='research/proved-bounds/fermions-cells/'
shape_code=obj(index,pin,base+'shapes.py','505a5c0a971a5fa8f5188e22cedaa73affd90381').decode()
# Clone existing parse function exactly, only standard re import (no numpy dependency in parse).
ns={'re':re}; exec(shape_code[shape_code.index('def parse('):shape_code.index('def free(')],ns)
assert ns['parse'](ID)==((12,32,False),168,8.0,0.0)
proof=obj(index,pin,base+'proof.py','e20ccc37d4a5d2aadb1fdd253791c5c03126efc6').decode()
floor_code=obj(index,pin,base+'floors.py','2cb984fe47f88242856a7d9cbc984f51926c1eda').decode()
assert 'min(cell[:2]) >= max(max(b.boxes)' in proof
assert '- 1e-13 * abs(self.lam[0]) - 1.001 * lost, lost' in proof
assert '1.001 * C.floor(c, q["density"])[1]' in floor_code
# Independent undirected graph exhaustive distance; charge-label test for every directed spin hop.
def graph(a,b,periodic):
    sites=list(itertools.product(range(a),range(b))); edges=set()
    for u,v in itertools.combinations(sites,2):
        d0,d1=abs(u[0]-v[0]),abs(u[1]-v[1])
        if periodic: d0,d1=min(d0,a-d0),min(d1,b-d1)
        if d0+d1==1: edges.add((u,v))
    return sites,edges
o,oe=graph(6,16,False); p,pe=graph(12,32,True)
owner={site:(site[0]//6,site[1]//16) for site in p}
tile_labels=list(itertools.product(range(2),repeat=2))
mapped=set()
for i,j in tile_labels:
    edges={tuple(sorted(((a[0]+6*i,a[1]+16*j),(b[0]+6*i,b[1]+16*j)))) for a,b in oe}
    assert len(edges)==len(oe) and not(edges & mapped) and edges<=pe
    mapped|=edges
inside={e for e in pe if owner[e[0]]==owner[e[1]]}
cross=pe-inside
assert mapped==inside and len(oe)==170 and len(pe)==768 and len(inside)==680 and len(cross)==88
assert len(p)==384 and all(sum(v==t for v in owner.values())==96 for t in tile_labels)
perm=[(x+6*i,y+16*j,s) for i,j in tile_labels for s in (0,1) for x,y in o]
assert set(perm)=={(x,y,s) for x,y in p for s in (0,1)} and len(perm)==768
nd=nc=0
for a,b in pe:
    for u,v in [(a,b),(b,a)]:
        for s in (0,1):
            charge={(t,ss):0 for t in tile_labels for ss in (0,1)}
            charge[owner[u],s]+=1; charge[owner[v],s]-=1
            assert sum(charge.values())==0 and (all(c==0 for c in charge.values()))==(owner[u]==owner[v])
            nd+=1; nc+=int(owner[u]!=owner[v])
assert nd==3072 and nc==352
assert F(2*168,384)==F(7,8)
rows={}
for name,box,ref,npz,meta,br in [
    ('w9',9,pin,'250f4cdea4d1610493536d016c1481f92a38f192','d761d60501bb329f47c228c13ef592daa567574d','86dbd8bdf336cd82f227e82c10f7359a3fb0bc48'),
    ('n7',7,'3961b48eac2dfe887317f77e87a003dbe044658e','33613b440a566007bbd3064ff728f46cc6a4d86f','1d8d732b0a6abe75129747d691f305c558ddd132','3d2b576fc65665fadf2462bcb152224f360c480c')]:
    fraw=obj(index,ref,base+'floors/'+name+'_U8.json',meta); f=json.loads(fraw)
    raw=obj(index,ref,base+'certificates/'+name+'_U8.npz',npz); q=qmeta(raw)
    text=obj(index,ref,base+'breaker/checked.txt',br).decode()
    assert (f['U'],f['tp'],f['density'],f['box'])==(8,0,.875,box)
    assert (q['U'],q['tp'],q['density'])==(8,0,.875) and not q.get('side') and max(q['odd']+q['even'])==box
    assert lam0(raw)==f['mu']
    line,=[l for l in text.splitlines() if l.startswith(name+'_U8 value ')]
    assert float(line.split()[2])==f['value']
    assert 12>=box and 32>=box and f['lost']['12x32']>0
    v=adj(f['value'],False); m=adj(abs(f['mu']),True); loss=adj(f['lost']['12x32'],True)
    bound=v-loss-F(1,10**13)*m-F(1,10**12)
    ticks=(bound*10**6).__floor__()
    chosen=F(ticks,10**6)
    assert chosen<=bound<chosen+F(1,10**6)
    rows[name]={'value_down':str(v),'mu_up':str(m),'loss_up':str(loss),'guarded_parent_per_site':str(bound),'ticks':ticks,'per_site':str(chosen),'parent_total':str(chosen*384),'child_total':str(chosen*96)}
d=F(rows['w9']['per_site'])-F(rows['n7']['per_site'])
assert d>=F(5,1000)
print(json.dumps({'verdict':'PASS','target':ID,'parent_shape':[12,32],'parent_charges':[168,168],'parent_evidence':'inherited bounded-rounding','geometry':{'open':len(oe),'periodic':len(pe),'inside':len(inside),'cross':len(cross),'sites':len(p),'spin_orbitals':len(perm),'directed':nd,'directed_cross':nc},'rows':rows,'gain_site':str(d),'gain_total':str(d*96),'sha256_git_objects':evidence,'correct_shape_hash':'505a5c0a971a5fa8f5188e22cedaa73affd90381','scope':'archived shape-specific exact algebra; no blind trial data or new PSD proof'},indent=2,sort_keys=True))
