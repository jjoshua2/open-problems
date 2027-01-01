from math import comb,factorial
from fractions import Fraction as F
from decimal import Decimal,localcontext
from pathlib import Path
import hashlib,json
P=Path(__file__).resolve().parent
raw=(P/'sources/research_certified-tV-P16-V10-complete-charge-hull_prospective_sources_source.json').read_bytes();assert hashlib.sha1(b'blob '+str(len(raw)).encode()+b'\0'+raw).hexdigest()=='d5ff2ebe8f4a3e9a245d8536eb05fc0325fc3f7c'
s=json.loads(raw,parse_float=F);assert s['model']=='tV' and s['lattice']=='square' and s['boundary']=='P' and s['n_sites']==16 and s['params']=={'Nf':5,'V':10}
source=read=json.loads((P/'sources/evidence/EXACT.json').read_text())
# Exact directed energy/gap and field packet pins (no numerical H calculation).
E0=(F('-1.057894059911091'),F('-1.057894059911090'));E1=(F('-1.057893941051452'),F('-1.057893941051451'));D=(E1[0]-E0[1],E1[1]-E0[0]);assert D==(F('1.18859638e-7'),F('1.18859640e-7')) and D[0]>0
N8_other_gap=F(11)-E0[1];assert N8_other_gap>12
q0=11/(11-E0[0]);q1=11/(11-E1[0]);assert q0==F(source['p0_lower']['exact']) and q1==F(source['p1_lower']['exact']);q=min(q0,q1);assert q>=F('.9122654375088')>F('.9122654')
M2=F(source['M10_squared_lower']['exact']);assert M2==F(source['M10_abs_lower']['exact'])**2 and M2>=F('.716502189559')
# Exact centered charge guard: right/left particle-hole pair, using N7 all-real-mu exclusion and N<=6 slopes from crossing.
mu_star_upper=F('1.2416201046482275');n7_excess=F(217788049950281,1200000000000000);gap7=20-mu_star_upper+n7_excess;gap_le6=2*(20-mu_star_upper);gapcharge=min(gap7,gap_le6)
assert gapcharge-F('0.000001')==F(source['mu20_improved_margin_t']['exact']) and gapcharge>F('18.9')
# Full Fock counts including all degeneracies: one fermion per spinless site, direct sum all 17 particle sectors.
counts=[comb(16,n) for n in range(17)];assert sum(counts)==2**16 and counts[8]==12870
remaining_N8=counts[8]-2;remaining_other=sum(counts[:8])+sum(counts[9:]);assert (remaining_N8,remaining_other)==(12868,52666)
# Taylor sums on exact rationals. Positive omitted terms => strict exp lower.
def exp_partial(x,k):return sum((F(x)**n/F(factorial(n)) for n in range(k+1)),F(0))
e15=exp_partial(15,32);e23=exp_partial(23,42);assert e15>3_000_000 and e23>9_000_000_000
Tlo=F('0.0001');Thi=F('0.8');assert 12/Thi==15 and F('18.9')/Thi>23
d=D[1]/Tlo;assert d==F('0.00118859640');x=d/2
R=F(remaining_N8,3_000_000)+F(remaining_other,9_000_000_000)
p=(2-d)/(2-d+R);assert p>F('.9978')
dist=1-p+d/4;assert dist<F('.0025')
checker=p*F('.9122654');checker_exact=p*q;assert checker>F('.9102') and checker_exact>=checker
chi= p*F('.716502189559')*(1-x*x/3);chi_exact=p*M2*(1-x*x/3);assert chi>F('.7149') and chi_exact>=chi and chi_exact<1
with localcontext() as ctx:
 ctx.prec=75
 def pp(v):return {'exact':str(v),'decimal':str(Decimal(v.numerator)/Decimal(v.denominator))}
 out=dict(model=s['instance_id'],source='d5ff2ebe8f4a3e9a245d8536eb05fc0325fc3f7c',tau=[pp(Tlo),pp(Thi)],delta=[pp(v) for v in D],N8_other_gap=pp(N8_other_gap),charge_gap_center_zero_field=pp(gapcharge),sector_dimensions=counts,Fock_dimension=sum(counts),N8_other=remaining_N8,other_particles=remaining_other,exp15_degree32=pp(e15),exp23_degree42=pp(e23),d=pp(d),R_upper=pp(R),p_strict_lower=pp(p),trace_distance_strict_upper=pp(dist),checker_strict_lower_conservative=pp(checker),checker_strict_lower_exact_prior=pp(checker_exact),chi_kBT_strict_lower_conservative=pp(chi),chi_kBT_strict_lower_exact_prior=pp(chi_exact),chi_kBT_upper=pp(F(1)),check='PASS exact inequalities, no eigensolve')
 print(json.dumps(out,indent=2))
