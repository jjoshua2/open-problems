from pathlib import Path
import json,csv,hashlib,ast,re,struct,itertools
from fractions import Fraction as F
from math import comb
D=Path('../upper_coverage_design')
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def blob(b):return hashlib.sha1(('blob %s\0'%len(b)).encode()+b).hexdigest()
assert sha(D/'STO8-GUARDED.json')=='2564b6d5968a5ccf6ca6a31b996ad550534719e93caa02c3b3a25b9aca27803d'
assert sha(D/'STO8-RECEIPT.md')=='3ae007d9bb665d1380fcfdb1c72d39c1040062ac6fc4fecdae3ba9ed08daf19e'
assert blob(Path('atoms.py.readonly').read_bytes())=='a8f125c016d0e2b35d9e1be87e1656bfa70d0ec0'
assert blob(Path('results.txt').read_bytes())=='e37fae7e09ef985b3edade4784928cf0dc40948f'
rows=json.load(open(D/'STO8-GUARDED.json'));scopes={r['id']:r for r in json.load(open(D/'recovered-source.json'))}
tree=json.load(open('../expansion_eph_design/source/catalogue-tree.json'));assert tree['sha']=='f98923b811e2e8b76bb8ffd1bcebd13217828984' and not tree['truncated']
paths={x['path']:x['sha'] for x in tree['tree']}
src=ast.parse(Path('atoms.py.readonly').read_text());atoms=ast.literal_eval(next(a.value for a in src.body if isinstance(a,ast.Assign) and any(isinstance(t,ast.Name) and t.id=='ATOMS' for t in a.targets)))
# Read only original historical numbers; no numerical H/CI construction, no eigensolver.
old={}
for line in Path('results.txt').read_text().splitlines():
 m=re.fullmatch(r'([^ ]+) +([^ ]+) <= E <= ([^ ]+) +width ([^ ]+)',line);assert m
 old[m[1]]=(F(m[2]),F(m[3]))
low={r['instance']:r for r in csv.DictReader(open('lower.csv'))}
prior=list(csv.DictReader(open('../qmbl_two_sided_census/census_with_aliases.csv')))
unique={r['instance'] for r in prior if r['same_binary32_total']=='True'};assert len(unique)==47
prior_bin=json.load(open(D/'STO8-BINARY32.json'));prior_bin={x['instance']:x for x in prior_bin}
# Propose float32 candidate via packing, then certify exact rational nearest-neighbour midpoints,
# so host float conversion is not trusted. All endpoints are finite normal negative and simple.
def decode(u):
 s=-1 if u>>31 else 1;e=(u>>23)&255;m=u&0x7fffff
 assert 0<e<255
 return s*F((1<<23)+m)*F(2)**(e-127-23)
def exact_bin(lo,hi):
 u=int.from_bytes(struct.pack('>f',float((lo+hi)/2)),'big');f=decode(u)
 assert u>>31==1
 a=(decode(u+1)+f)/2;b=(decode(u-1)+f)/2
 assert a<lo<=hi<b
 return u,f,lo-a,b-hi
def car(initial,ann,cre):
 d=list(initial);sign=1
 for i in ann:
  k=d.index(i);sign*=(-1)**k;d.pop(k)
 for i in cre:
  assert i not in d;k=sum(j<i for j in d);sign*=(-1)**k;d.insert(k,i)
 return tuple(d),sign
out=[]
for r in rows:
 id=r['instance'];s=scopes[id];scope=r['scope']
 assert s['sha']==r['source_blob']==paths['data/'+id+'.json']
 assert s['model']=='Atom' and s['boundary']=='O' and s['n_sites']==1 and s['params']==scope
 key=id.split('/')[1].removesuffix('_sto3g');Z,nu,nd,e1,e2=atoms[key]
 assert (Z,nu,nd)==(scope['Z'],scope['N_up'],scope['N_dn']) and nu+nd==Z-scope['charge'] and scope['basis']=='STO-3G'
 assert int(key.split('_s')[1])==nu-nd
 assert all(F(e)>0 for e in e1+e2) and e1!=e2
 L,U=old[id];assert L==F(r['reported_L']) and U==F(r['reported_U']) and -127<L<U<0
 l,u=F(r['guarded_L']),F(r['guarded_U']);assert l==L-F(1,10**12) and u==U+F(1,10**12)
 bits,fb,ml,mu=exact_bin(l,u);assert prior_bin[id]['binary32_hex']==f'{bits:08x}' and F(prior_bin[id]['exact_bin'])==fb and F(prior_bin[id]['exact_width'])==u-l
 assert id not in unique
 lr=low[id];prev=F(lr['storage_total_lower_exact']);assert F(lr['storage_per_physical_factor'])==1 and lr['historical_row_count']=='1' and lr['proof_key']=='STO'
 assert prev>l and abs(prev-L)<=F(1,10**13)
 m=[x for x in Path('lower.md').read_text().splitlines() if x.startswith('| '+id+' |')];assert len(m)==1
 dets=[a+tuple(5+x for x in b) for a in itertools.combinations(range(5),nu) for b in itertools.combinations(range(5),nd)]
 assert len(dets)==len(set(dets))==comb(5,nu)*comb(5,nd)
 counts={0:0,1:0,2:0,3:0}
 for A,B in itertools.product(dets,repeat=2):
  x=[p for p in A if p not in B];y=[p for p in B if p not in A];assert len(x)==len(y)
  counts[min(len(x),3)]+=1
  if len(x)>2:continue
  sign=1
  for t,D in ((x,A),(y,B)):
   for k,p in enumerate(t):sign*=(-1)**(D.index(p)-k)
  final,cs=car(B,y,reversed(x));assert final==A and sign==cs
 out.append(dict(id=id,source_blob=r['source_blob'],scope=scope,reported_L=str(L),reported_U=str(U),old_registry_L=str(prev),guarded_L=str(l),guarded_U=str(u),width=str(u-l),binary32_hex=f'{bits:08x}',binary32_exact=str(fb),midpoint_margins=[str(ml),str(mu)],dets=len(dets),determinant_pair_difference_count=counts,no_prior_strict_overlap=True))
Path('independent-receipt.json').write_text(json.dumps(dict(source_authentication='official tree blob IDs + recovered source metadata; raw fetch independently attempted 404',rows=out,prior_all_binary32_count=len(unique),no_new_eigensolve=True),indent=2)+'\n')
print('8 historical lines, all exact formatting guards and strict binary32 midpoints; sector determinant CAR signs complete; no eigensolve')
