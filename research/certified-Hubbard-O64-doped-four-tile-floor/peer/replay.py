import csv, hashlib, io, itertools, json, pathlib, re, subprocess
from fractions import Fraction as F
root=pathlib.Path(__file__).resolve().parents[1]
index=root/'qmbl-index-morning'
source=root/'Hubbard-O64-doped-design/source-repo'
def git(repo,*args):
    return subprocess.check_output(['git','-C',str(repo),*args])
def blob(repo,key):
    raw=git(repo,'cat-file','blob',key)
    assert hashlib.sha1(b'blob '+str(len(raw)).encode()+b'\0'+raw).hexdigest()==key
    evidence[key]=hashlib.sha256(raw).hexdigest()
    return raw
def obj(repo,ref,path,key):
    assert git(repo,'rev-parse',f'{ref}:{path}').decode().strip()==key
    return blob(repo,key)
evidence={}
cat='f98923b811e2e8b76bb8ffd1bcebd13217828984'
O='Hubbard/square_64_O_28_8'; P='Hubbard/square_256_P_112_8'
for tag,oid,n,N,bc,loc in [(O,'28a28c9b64467af47a3dd0e18316d8185c968079',64,28,'O','8 × 8'),(P,'46c8defb63603161cd075c996fcfe8e5b0c0a045',256,112,'P','16x16')]:
    raw=obj(source,cat,'data/'+tag+'.json',oid)
    j=json.loads(raw,parse_float=F)
    assert (j['model'],j['lattice'],j['n_sites'],j['boundary'],j['params'],j['instance_id'])==('Hubbard','square',n,bc,{'Nf':N,'U':8},tag)
    notes=' '.join(r.get('verified',{}).get('note','') for r in j['rows'])
    assert loc in notes and 't = 1' in notes or loc in notes and 't=1' in notes
    assert 'open boundary conditions along both x and y' in notes if bc=='O' else '(112,112)' in notes or '(112, 112)' in notes
# Build all undirected pairs independently by exhaustive coordinate distance.
def graph(L,periodic):
    sites=list(itertools.product(range(L),repeat=2))
    pairs=set()
    for a,b in itertools.combinations(sites,2):
        dif=[abs(x-y) for x,y in zip(a,b)]
        if periodic: dif=[min(d,L-d) for d in dif]
        if sum(dif)==1: pairs.add((a,b))
    return sites,pairs
o,oe=graph(8,False); p,pe=graph(16,True)
tiles={(i,j):{(x+8*i,y+8*j) for x,y in o} for i,j in itertools.product(range(2),repeat=2)}
assert sum(map(len,tiles.values()))==len(p)==len(set.union(*tiles.values()))==256
owner={site:tile for tile,ss in tiles.items() for site in ss}
inside={e for e in pe if owner[e[0]]==owner[e[1]]}
cross=pe-inside
mapped=set()
for (i,j),ss in tiles.items():
    local={tuple(sorted(((a[0]+8*i,a[1]+8*j),(b[0]+8*i,b[1]+8*j)))) for a,b in oe}
    assert local <= pe and len(local)==len(oe)
    assert all(a in ss and b in ss for a,b in local)
    assert not (mapped & local)
    mapped |= local
assert mapped==inside
assert (len(oe),len(pe),len(inside),len(cross))==(112,512,448,64)
# Sharp local species numbers, constructed by direct symbolic charge-change test for every directed edge.
directed=0; crossing_species=0
for a,b in pe:
    for x,y in [(a,b),(b,a)]:
        for spin in (0,1):
            charge={(tile,s):0 for tile in tiles for s in (0,1)}
            charge[owner[x],spin]+=1; charge[owner[y],spin]-=1
            assert sum(charge.values())==0
            assert (all(c==0 for c in charge.values()))==(owner[x]==owner[y])
            directed+=1
            crossing_species+=int(owner[x]!=owner[y])
assert directed==2048 and crossing_species==256
# Source proof pins and scope.
pin='b7f08652a901a381ad55690a670dc566bc49cf92'
base='research/proved-bounds/fermions-cells/'
w9=obj(index,pin,base+'certificates/w9_U8.npz','250f4cdea4d1610493536d016c1481f92a38f192')
f=json.loads(obj(index,pin,base+'floors/w9_U8.json','d761d60501bb329f47c228c13ef592daa567574d'),parse_float=F)
br=obj(index,pin,base+'breaker/checked.txt','86dbd8bdf336cd82f227e82c10f7359a3fb0bc48').decode()
assert 'w9_U8 value -0.8155145066374064' in br
assert (f['U'],f['tp'],f['density'],f['box'])==(8,0,F(7,8),9)
assert F(2*112,256)==f['density'] and 16>=f['box']
parent_floor=f['value']-f['lost']['16x16']
pin2='059321f8f417e0e5b71fcb0f34fca92dbfd7114c'
base2='research/proved-bounds/fermions-wide/'
obj(index,pin2,base2+'certificates/mid_U8_n0875.npz','3b92bffe6d052ca2365e9f48303bd8c8300df23b')
fcsv=obj(index,pin2,base2+'floors.csv','552733018e060e935134287b1716ff9c67f2935d').decode()
br2=obj(index,pin2,base2+'breaker/REPORT.md','9fa32780a40f47dae6f5e8e24a01b3440dea8f49').decode()
assert 'every density, every N_up, N_dn | **SOUND**' in br2
oldrows=[r for r in csv.DictReader(io.StringIO(fcsv)) if r['instance']==P]
assert len(oldrows)==1 and oldrows[0]['certificates']=='mid_U8_n0875'
# Use only registered outward values, never raw numerical parent as child endpoint.
ref='795343240ef0077fbbcf7f47ad3eeb2d1dc6f7cc'
reg=git(index,'show',ref+':CERTIFIED_LOWER_BOUNDS.md').decode()
lines=[l for l in reg.splitlines() if l.startswith('| '+P+' |')]
def row(key):
    line,=[l for l in lines if key in l]
    a,b,c,method,status=[x.strip() for x in line.strip('|').split('|')]
    assert status=='ready' and a==P
    return F(b.split()[0]),F(c)
new_site,new_total=row('HUB-RANGE-2')
old_site,old_total=row('FSOS-W')
assert new_site<=parent_floor and old_site==F(oldrows[0]['floor'])
assert new_total==new_site*256 and old_total==old_site*256
assert 4*28==112 and 4*64==256
new_child=new_total/4; old_child=old_total/4
delta=(new_child-old_child)/64
assert delta>=F(5,1000)
print(json.dumps({'verdict':'PASS','parent_outward_per_site':str(new_site),'old_parent_outward_per_site':str(old_site),'new_total_child':str(new_child),'old_total_child':str(old_child),'new_per_site_child':str(new_child/64),'gap_per_site':str(delta),'gate':'>=.005','geometry':{'open_edges':len(oe),'periodic_edges':len(pe),'inside':len(inside),'cross':len(cross),'directed_species_count':directed,'cross_species_moves':crossing_species,'onsite':len(p)},'sha256_authenticated_git_blobs':evidence,'scope':'exact algebra, inherited bounded-rounding certificates; no blind state access'},indent=2,sort_keys=True))
