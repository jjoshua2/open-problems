import json,hashlib
from pathlib import Path
from itertools import product,combinations
from collections import Counter,defaultdict
p=Path('qmbl_pyrochlore_even_frozen');w=json.loads((p/'selected_integer.json').read_text());G=w['graph']
assert G==json.loads((p/'graphS321.json').read_text())
geo=json.loads((p/'geometry.json').read_text());offs=json.loads((p/'block_geometry.json').read_text())['offsets']
raw=(p/'official.json').read_bytes();assert hashlib.sha1(b'blob '+str(len(raw)).encode()+b'\0'+raw).hexdigest()=='01d13f6993f650371be90c57fb622f8605c7de65'
D=[(0,0,0),(1,0,0),(0,1,0),(0,0,1)]
def add(a,b):return tuple(x+y for x,y in zip(a,b))
def sub(a,b):return tuple(x-y for x,y in zip(a,b))
def scale(a,s):return tuple(x*s for x in a)
def det(b):
 a,c,d=b
 return sum(a[i]*(c[(i+1)%3]*d[(i+2)%3]-c[(i+2)%3]*d[(i+1)%3])for i in range(3))
def ring(k,origin):
 a,b,c=[D[i]for i in list(combinations(range(4),3))[k]]
 ii,jj,kk=list(combinations(range(4),3))[k]
 # opposite walk: A0→B(a)→A(a-b)→B(a-b+c)→A(c-b)→B(c)→A0
 p0=origin;p1=add(origin,sub(a,b));p2=add(origin,sub(c,b))
 return [(p0,ii),(p1,jj),(p1,kk),(p2,ii),(p2,jj),(p0,kk)]
B=list(map(tuple,G['basis']));shape=G['shape'];assert abs(det(B))==12
coord=list(map(tuple,G['coords']));assert len(coord)==24 and set(coord)==set(product(range(3),range(2),range(1),range(4)))
local={}
for block,(x,y,z,t) in enumerate(coord):
 trans=tuple(sum(a*b[j]for a,b in zip((x,y,z),B))for j in range(3))
 i,port_i,j,port_j,delta=geo['pairs'][t]
 for r,(k,port) in enumerate(((i,port_i),(j,port_j))):
    sites=ring(geo['labels'][k][0],add(tuple(offs[k]),trans))
    for h in range(6):local[block,6*r+h]=sites[(port-1+h)%6]
assert len(set(local.values()))==288
physical=set()
for a,b,I,J in G['links']:
 for i,j in product(I,J):physical.add(tuple(sorted(((a,i),(b,j)))))
for a in range(24):
 for i,j in geo['internal_edges']:physical.add(tuple(sorted(((a,i),(a,j)))))
assert len(physical)==656
for repeat in ((2,2,2),(2,3,2)):
 period=[scale(b,n*r)for b,n,r in zip(B,shape,repeat)]
 den=det(period)
 def quo(p):
    return tuple((det([p if j==i else period[j]for j in range(3)])%abs(den))for i in range(3))
 copies=list(product(*map(range,repeat)));sites={}
 for cell in copies:
    t=tuple(sum(a*b[j]*n for a,b,n in zip(cell,B,shape))for j in range(3))
    for key,(pos,f) in local.items():
        p=(quo(add(pos,t)),f)
        assert p not in sites;sites[p]=(cell,key)
 assert len(sites)==4*abs(den)
 tetra=defaultdict(list)
 for (pos,f),(cell,key) in sites.items():
    delta=quo(D[f])
    tetra[pos,0].append((cell,key))
    tetra[tuple((a+b)%abs(den)for a,b in zip(pos,delta)),1].append((cell,key))
 assert len(tetra)==2*abs(den) and all(len(v)==4 for v in tetra.values())
 bonds=set()
 for vs in tetra.values():
    for a,b in combinations(vs,2):
        key=tuple(sorted((a,b)));assert key not in bonds;bonds.add(key)
 assert len(bonds)==3*len(sites)
 actual=Counter()
 for (ca,a),(cb,b) in bonds:
    if ca==cb:actual[tuple(sorted((a,b)))]+=1
 assert actual=={k:len(copies)for k in physical}
 assert len(bonds)-len(copies)*656==len(copies)*208
 print('independent periodic tile geometry',repeat,len(sites),len(bonds),'per tile',656,208)
print('official raw pin and literal diamond graph reconstruction PASS')
