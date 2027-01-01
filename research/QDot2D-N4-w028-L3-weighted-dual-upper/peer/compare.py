from pathlib import Path
from fractions import Fraction as F
from math import factorial
import json,hashlib,subprocess
C=Path(__file__).resolve().parent;P=C.parent/'qdot_N4_dual_upper_peer_run';A=C.parent/'QDot_N4_w028_L3_weighted_dual_author_fresh'
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def read(p):return json.loads(p.read_text())
for base,m,h in [(P,'PRELOCK.sha256','7307dc10e20820da1b477b62e0881f6fe3c0ddf6341a660e2e4a556d245fed9d'),(P,'PRECOMPARE.sha256','ff10ec87519fc172db536111adf0efa2caa5ce1698b8a7b44658c64163ab58c0'),(P,'FINAL-INDEPENDENT.sha256','b370591dfab9b5f25f87bed1e91b96187c4ef263188a0643bacb838316c75034'),(A,'FINAL.sha256','0f81a1dbaf145413cdf94e03b6d5e00b815b409028e22fb94fe429ce5543ec17')]:
 assert sha(base/m)==h
 assert subprocess.run(['sha256sum','-c',m],cwd=base,stdout=subprocess.DEVNULL).returncode==0
assert sha(A/'RESULT.json')=='195c7f0f6521819be56d40c8ddcd2494a12b5c6e91fc5ca35e57a09fa5603159'
assert sha(A/'DESIGN.md')==sha(P/'design/DESIGN-v2.md')=='88bc9b90a62458c3f8328f602d693456873caf052fd4ad2deb6b64394d8b81e4'
assert (A/'inputs/official.json').read_bytes()==(P/'design/sources/d48f26710805c00d7bc0c21ed1c2e00cc5f6b262').read_bytes()
def peerpoly(a):
 den=int(a['den']);p={tuple((int(k)>>(4*i))&15 for i in range(6)):F(int(c),den) for k,c in a['terms']};assert len(p)==len(a['terms']);return p
def authpoly(a):
 den=int(a['denominator']);p={tuple(r[:6]):F(int(r[6]),den) for r in a['polynomial']};assert len(p)==len(a['polynomial']);return p
def pairkey(r):return tuple(F(v) for v in r)
pa=read(A/'PAIR-DECOMP.json');pp=read(P/'CHARTS.json');pc={pairkey(x['p']):(i,x) for i,x in enumerate(pp)};assert len(pa)==len(pc)==6
for a in pa:
 pa_key=pairkey(a['pair']);i,p=pc[pa_key];assert list(map(F,a['weights']))==list(map(F,p['normalized_weights']))
 for m in range(4):
  ap={tuple(row[:3])+ (0,0,0):F(row[3]) for row in a['W'][m]};assert ap==peerpoly(p['W'][m]),(a['pair'],m)
 print('pair',a['pair'],'=> peer label',p['pair'],'all four weights and exact W_m polynomials agree')
ac=read(A/'JACOBI.json');pcf=read(P/'COEFFICIENTS.json');pcf={(x['m'],x['n']):x for x in pcf};assert len(ac)==len(pcf)==52
for a in ac:
 p=pcf[(a['m'],a['n'])];assert F(a['I'])==F(p['I']) and F(a['h'])==F(p['h']) and list(map(F,a['coeff']))==list(map(F,p['jacobi']));assert F(a['I'])/F(a['h'])==F(p['I'])/F(p['h'])
print('all 52 Jacobi coefficients and I,h,I/h exact, n0..12 (tail only n12)')
ar=read(A/'RESULT.json');pr=read(P/'RESULT.json');vn=F(2,5);rows=[]
for n in range(12):
 a=read(A/f'w{n:02}.json');p=read(P/f'W{n:02}.json');b=p if n==0 else p['combined'];apoly=authpoly(a);ppoly=peerpoly(b);assert apoly==ppoly,(n,'homogeneous canonical polynomial');a_component=ar['components'][n];assert a_component['hash']==sha(A/f'w{n:02}.json')
 if n==0:sr=F(316,21)**2;sn=sr*vn;dual=F(0)
 else:sr=F(p['normalized_norm']);sn=F(p['sphere_norm']);assert sr==sn/vn;dual=F(p['dual'])
 assert F(a['sphere_ratio'])==sr and F(a_component['sphere'])==sr and F(a['dual_component'])==dual and F(a_component['dual'])==dual
 # Cross-check radial norm conversion only from already archived sphere norm, not new integral.
 assert F(a['gaussian_norm'])==sn*factorial(5+2*n)/2 and F(a_component['gaussian'])==F(a['gaussian_norm'])
 assert a_component['terms']==len(apoly)==len(ppoly)
 rows.append(dict(n=n,terms=len(apoly),normalized_sphere= str(sr),dual=str(dual),author_sha256=sha(A/f'w{n:02}.json'),peer_sha256=sha(P/f'W{n:02}.json')))
 print('n',n,'all',len(apoly),'canonical rational monomials and norms/dual match')
pt=read(P/'TAIL.json');pg={pairkey(x['p']):(i,x) for i,x in enumerate(pp)}
for a in ar['tail_pairs']:
 i,x=pg[pairkey(a['pair'])];wm=list(map(F,x['normalized_weights']));assert wm==list(map(F,a['weights']))
 av=[]
 for m in range(4):
  x12=pcf[(m,12)];x0=pcf[(m,0)];av.append(F(x12['I'])**2/(F(x12['h'])*F(x0['h'])*4*12*17))
 assert av==list(map(F,a['a12']));pv=list(map(F,pt['pair_terms'][i]));assert pv==[w*j*F(144,11) for w,j in zip(wm,av)] and F(a['upper'])==sum(pv)
 print('tail pair',a['pair'],'all four exact weighted terms and sum',a['upper'])
assert F(ar['tail'])==F(pt['six_cauchy'])==F(pr['tail_sum']) and F(ar['low'])==F(pt['low_sum'])==F(pr['low_sum']) and F(ar['upper'])==F(pr['c2'])==F(pt['upper'])
assert sum(F(r['dual']) for r in rows)==F(ar['low'])
rad=ar['radial'];u=F('3.714488556990680');e5=F('11.465695766485468');w=F(7,25);a_ml,a_mu=F(rad['mu_lower']),F(rad['mu_upper']);p_ml,p_mu=map(F,pr['mu_bracket']);a_rl,a_ru=F(rad['root_lower']),F(rad['root_upper']);p_rl,p_ru=map(F,pr['root_bracket'])
assert a_ml<=p_ml<=p_mu<=a_mu and a_rl<=p_rl
for ml,rl,ru in [(a_ml,a_rl,a_ru),(p_ml,p_rl,p_ru)]:
 assert 2*rl*(rl-e5)**2<=ml**2/w<2*ru*(ru-e5)**2
pideal=F(pr['ideal']);aideal=w*(1+a_rl)-a_mu**2/96;assert pideal>=aideal
assert F(rad['ideal_floor'])==F((pideal*10**15)//1,10**15)==F((aideal*10**15)//1,10**15)
a_phys=F(rad['physical_lower_exact']);p_phys=min(pideal-F(pr['c2']),F('3.81625649'));assert a_phys==min(aideal-F(ar['upper']),F('3.81625649')) and p_phys>=a_phys
assert F(rad['physical_lower_tick'])==F(pr['full_lower_floor'])==F((a_phys*10**15)//1,10**15)==F((p_phys*10**15)//1,10**15)
assert F(rad['margin_exact'])==a_phys-u and F(pr['physical_margin'])==F(pr['full_lower_floor'])-u
assert ar['c_gate']==pr['secondary_c2']==False and rad['material_pass']==pr['primary_physical']==False and pr['status']=='NONWIN'
print('PASS exact low/exterior/upper, independent directed roots and same downward physical tick, both gates NONWIN')
result=dict(status='EXACT CROSS PASS / NONWIN',canonical_polynomials=12,monomials_total=sum(r['terms'] for r in rows),n_rows=rows,jacobi_rows=52,per_pair_m=24,tail_pairs=6,low=ar['low'],tail=ar['tail'],upper=ar['upper'],physical_tick=rad['physical_lower_tick'],peer_floor=pr['full_lower_floor'],peer_margin=pr['physical_margin'],c_gate=False,physical_gate=False,root_convention='author 30-digit mu bounds and 140 bisections versus peer 60-digit mu bounds and 200 bisections; brackets each sign valid, nested mu, peer tighter lower, downward 15-digit physical and ideal ticks exactly identical',serialization='author explicit six exponents and integer/denominator; peer packed base16 keys and common denominator; compared exact canonical rational maps, order independent. Author pair order three same then three opposite, peer unordered particle combinations lexicographic, matched by exact p vector.')
(C/'CROSS.json').write_text(json.dumps(result,indent=2)+'\n')
