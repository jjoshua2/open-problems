"""Coverage audit of every official pinned molecule variant, all source files SHA checked."""
from pathlib import Path
import json,hashlib,collections,re
ROOT=Path(__file__).resolve().parent
symbols='H He Li Be B C N O F Ne Na Mg Al Si P S Cl Ar K Ca Sc Ti V Cr Mn Fe Co Ni Cu Zn'.split()
def req(x,context):
 if not x:raise ValueError(context)
def parse(path,sha):
 raw=path.read_bytes();req(hashlib.sha1(f'blob {len(raw)}'.encode()+b'\0'+raw).hexdigest()==sha,'blob '+str(path))
 m=json.loads(raw);p=m['params'];req(m['model']=='Molecule' and m['lattice']=='molecule' and m['boundary']=='O','model')
 z=sum(symbols.index(g['el'])+1 for g in p['geometry']);n=p['N_up']+p['N_dn'];req(n==m['n_electrons'] and len(p['geometry'])==m['n_sites'],'source metadata')
 comp=tuple(sorted(collections.Counter(g['el'] for g in p['geometry']).items()))
 return m,p,z,n,comp
co=collections.Counter();files=set();all_n=[];ecp_n=[]
manprev=json.load(open(ROOT/'previous_source_manifest.json'));req(len(manprev)==254,'previous count')
for id,r in manprev.items():
 m,p,z,n,comp=parse(ROOT/'coverage_previous'/(id.split('/')[-1]+'.json'),r['source_sha'])
 req(m['instance_id']==id and id not in files,'ID');files.add(id)
 req(not any(p.get(k) for k in ('variant','frozen_core','pseudopotential')) and n==z-p['charge'] and z<=30,'prior all-electron')
 co[(comp,'all-electron')]+=1;all_n.append(id)
for r in json.load(open(ROOT/'source_manifest.json')):
 m,p,z,n,comp=parse(ROOT/'official'/r['path'].split('/')[-1],r['sha']);id=m['instance_id'];req(id not in files,'duplicate');files.add(id)
 req(not any(p.get(k) for k in ('variant','frozen_core','pseudopotential')) and n==z-p['charge'] and z>30,'new all-electron')
 co[(comp,'all-electron')]+=1;all_n.append(id)
for r in json.load(open(ROOT/'excluded_source_manifest.json')):
 m,p,z,n,comp=parse(ROOT/'excluded_official'/r['path'].split('/')[-1],r['sha']);id=m['instance_id'];req(id not in files,'duplicate');files.add(id)
 v=p.get('variant','').lower();k=next((k for k,t in [('ccECP','ccecp'),('BFD','bfd'),('Stuttgart','stuttgart'),('eCEPP','ecepp')] if t in v),None)
 req(k is not None and n<z-p['charge'],'actual ECP and removed electrons')
 co[(comp,k)]+=1;ecp_n.append(id)
trans=str.maketrans('₀₁₂₃₄₅₆₇₈₉','0123456789');read=collections.Counter()
labels=json.load(open(ROOT/'official_readme_labels.json'))
for l in labels:
 l=l.translate(trans)
 m=re.match(r'^\(([^)]+)\)([0-9]+)',l)
 if m:f,fac=m[1],int(m[2])
 else:f=re.match(r'^[A-Za-z0-9]+',l)[0];fac=1
 c=collections.Counter()
 for el,n in re.findall(r'([A-Z][a-z]?)([0-9]*)',f):c[el]+=int(n or 1)*fac
 k=next((x for x in ('ccECP','BFD','Stuttgart','eCEPP') if x in l),'all-electron');read[(tuple(sorted(c.items())),k)]+=1
req(len(labels)==len(files)==348 and co==read,'README composition-and-variant matching')
req(len(all_n)==273 and len(ecp_n)==75,'coverage count')
print('PASS all 348 distinct pinned full Git blob inputs; matching README composition/variant counts.')
print('All-electron 273 (254 previous, 19 new); excluded 75 pseudopotential Hamiltonians, exact metadata.')
print(collections.Counter({k:sum(c for (comp,k2),c in co.items() if k2==k) for k in ('ccECP','BFD','Stuttgart','eCEPP')}))
