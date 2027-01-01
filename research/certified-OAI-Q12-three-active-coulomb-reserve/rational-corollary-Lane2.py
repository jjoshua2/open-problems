"""Independent source-level Q12 arithmetic, published K_t theorem premises only."""
from pathlib import Path
from fractions import Fraction as F
import csv,hashlib,json
P=Path('.')
def git(n):
 b=(P/n).read_bytes();return hashlib.sha1(f'blob {len(b)}\0'.encode()+b).hexdigest()
def sha(n):return hashlib.sha256((P/n).read_bytes()).hexdigest()
assert git('CLAIM.md')=='24e5b8f12aebb16139be9fe408012eca21535503'
assert sha('DESIGN.md')=='702bbb7e6bdfe78fb0b6e370328bb82427b3bd374d9d87f49ba78d815fe2aec2'
assert sha('REVIEW.md')=='c712bb311abd0068633c3c30d6016740dd4cb931480779b93c081f94aa24e41f'
assert git('BEST_CERTIFIED_LOWER_BOUNDS.csv')=='4d4fd02b62fcab4021cafd27b8c55ab6a9387e5b'
with open('BEST_CERTIFIED_LOWER_BOUNDS.csv') as f: rows=list(csv.DictReader(f))
# Fixed published K_t floors, NOT prior Q12 A output nor replay of historical coarse rows.
items=[('B',5,2,4,F(-3079087,1000000),F(1,20),'b4300fb853c7819fbcafea06fc2d24ebf425939a','55e600ef970a6d221967e250b8c1353e6840fb5a','a42dece07b473516281f05abaa00081127f0ce50','acb177778d110f3668bedbdcdcf4431f4a958ce7','1052f856ba4c19f0e340e8ca1367ce307401e177'),
('Al',13,10,6,F(-1130271,500000),F(3,100),'c4aaa4f93f81d667b54125c546bcd5986d2706f4','02ca549ec0c6b183d6bb58fe7be09888c1587daa','8bd82d294e82412ddf991ee9689eb0f23b491258','27c8a963e6290930f1a543dd8d81c86f7bfd5925','f75cc7333406572176c40fe978580732682aae9f')]
out=[]
for a,Z,core,t,L,gate,source,author,peer,am,pm in items:
 assert git(a+'-main.json')==git(a+'-pin.json')==source
 assert (P/(a+'-main.json')).read_bytes()==(P/(a+'-pin.json')).read_bytes()
 assert git(a+'-author-README')==author and git(a+'-peer-README')==peer and git(a+'-author-manifest')==am and git(a+'-peer-manifest')==pm and git(a+'-ecp')=='47de56dd165149bedb1a3bd5a1eef1a93139b889'
 x=json.loads((P/(a+'-main.json')).read_bytes());p=x['params'];instance=f'Atom/{a}_q0_s1_none_ccecp'
 assert x['instance_id']==instance and x['boundary']=='O' and x['n_electrons']==3 and p['element']==a and p['Z']==Z and p['core_electrons']==core and p['N_up']==2 and p['N_dn']==1 and p['basis']=='none' and p['variant']=='ccECP (Annaberdiyev et al.), from PySCF'
 y=[r for r in rows if r['instance']==instance];assert len(y)==1
 y=y[0];assert y['proof_key']==f'ATOM-{a.upper()}-SCALAR-CCECP-PAULI-INERTIA' and F(y['physical_lower_exact'])==F(y['storage_total_lower_exact'])==L and F(y['storage_per_physical_factor'])==1
 delta=F(1,5*t);R=L+delta;gain=R-F(y['physical_lower_exact'])
 tick=R.numerator*10**12//R.denominator;display=F(tick,10**12)
 assert display<=R<display+F(1,10**12) and gain>=gate and display-L>=gate
 def fs(x):return f'{x.numerator}/{x.denominator}'
 d=str(abs(tick)).zfill(13);ds=('-' if tick<0 else '')+d[:-12]+'.'+d[-12:]
 out.append(dict(instance=instance,fixed_t=t,published_K_floor=fs(L),exact_reserve=fs(delta),exact_H_lower=fs(R),exact_gain=fs(gain),required_gain=fs(gate),downward_12_decimal=ds,downward_display_exact=fs(display),display_gain=fs(display-L),official_git=source,author_proof_git=author,independent_proof_git=peer,proof_scope='pure analytic composition of previously independently certified K_t floor and separately proved universal reserve'))
print(json.dumps(dict(status='PASS',claim='5c778b55858d14c67b152af7454fb23db9e295ad',scope='pure analytic exact rational corollary, not a historical receipt replay',results=out),sort_keys=True,indent=2))
