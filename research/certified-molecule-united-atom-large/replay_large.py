"""Independent exact replay of candidate source, spin, bound and nuclear distances."""
import json,hashlib
from fractions import Fraction as Q
from decimal import Decimal
from pathlib import Path
from itertools import combinations
from collections import Counter
from independent_atom import verify
E='H He Li Be B C N O F Ne Na Mg Al Si P S Cl Ar K Ca Sc Ti V Cr Mn Fe Co Ni Cu Zn'.split()
def check(t,msg):
 if not t:raise ValueError(msg)
check(__debug__,'run without -O')
M={x['name']:x for x in json.load(open('source_manifest.json'))}
a={}
for w in json.load(open('atomic_witnesses.json')):
 p=w['best'];z,n=p['Z'],p['N'];u,d=p['spin'];s=u-d
 r=verify(w);check(Q(r['certified'])==Q(p['certified']),'atomic')
 a[z,n,s]=Q(r['certified'])
seen=set();pair_count=0
for r in json.load(open('results.json')):
 name=r['id'].split('/')[1]+'.json';m=M[name]
 raw=(Path('official/Molecule')/name).read_bytes()
 sha=hashlib.sha1(b'blob '+str(len(raw)).encode()+b'\0'+raw).hexdigest()
 check(sha==m['sha']==r['source_sha'],'source hash')
 d=json.loads(raw,parse_float=Decimal);p=d['params']
 check(d['instance_id']==r['id'] and d['model']=='Molecule' and d['lattice']=='molecule' and d['boundary']=='O','geometry type')
 check(p['basis']==r['basis'] and p['basis'] in ('none','aug-cc-pCVQZ','aug-cc-pCV5Z'),'basis')
 check(not any(p.get(k) for k in ('variant','pseudopotential','frozen_core')),'unsupported variant')
 g=p['geometry'];Z=[E.index(t['el'])+1 for t in g];xyz=[list(map(Q,t['r'])) for t in g]
 N=p['N_up']+p['N_dn'];s=p['N_up']-p['N_dn'];z=sum(Z)
 check((z,N,s)==tuple(r['atomic_key'])==(m['Z'],m['N'],m['spin']) and z-N==p['charge'],'sector')
 check(sum(Q(t,z) for t in Z)==1,'positive weight sum')
 pc={(i,j):(Q(dist),k) for i,j,dist,k in r['nuclear_pair_certificates']}
 S=10**12;V=Q(0)
 for j,i in combinations(range(len(g)),2):
  dist=sum((x-y)**2 for x,y in zip(xyz[i],xyz[j]));check(dist>0,'singular nuclei')
  low=0;high=1
  while high*high*dist<=S*S:high*=2
  while high-low>1:
   mid=(low+high)//2
   if mid*mid*dist<=S*S:low=mid
   else:high=mid
  check(pc.pop((i,j))==(dist,low),'nuclear floor')
  V+=Q(Z[i]*Z[j]*low,S);pair_count+=1
 check(not pc and V==Q(r['nuclear_lower_exact']),'nuclear total')
 check(a[z,N,s]+V==Q(r['lower_total'])==N*Q(r['lower_per_electron']),'total')
 check(r['id'] not in seen,'duplicate');seen.add(r['id'])
print('PASS independent exact replay',len(seen),'molecular IDs',pair_count,'pairs',len(a),'atomic spin witnesses')
