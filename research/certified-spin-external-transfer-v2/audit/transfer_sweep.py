"""Map credited exact square-folded certificates to confirmed QMBL P/O instances."""
from fractions import Fraction as F
from pathlib import Path
import re,csv,json,math
base=Path(__file__).resolve().parent.parent
rows=list(csv.DictReader(open(base/'qmbl_square_spin_bounds_v2/transfer.csv')))
source={}
for name in ('folded.log','folded_sweep.log'):
 for line in Path(name).read_text().splitlines():
  m=re.match(r'L (\d+) A .* LOWER (-?\d+/\d+) ',line)
  if m:source[int(m[1])]=F(m[2])
assert set(source)=={6,8,10,12,14,16,18,20,22}
m=re.search(r'L>=24 LOWER (-?\d+/\d+) ',Path('large_torus.log').read_text());assert m;large=F(m[1]);assert large==F(-11887985106523,17592186598610)
# O via direct finite embedding: globally twirl open trial density and tile 4 copies
# in 2L periodic torus; every intertile bond has zero expectation. No extrapolation.
for r in rows:
 n=int(r['n']);L=math.isqrt(n);assert n==L*L;target=L if r['boundary']=='P' else 2*L;assert r['boundary'] in ('P','O')
 candidate=large if target>=24 else source.get(target);old=F(r['spin_per_site']);new=max(old,candidate) if candidate is not None else old;changed=new>old
 r.update(prior_v2_spin_per_site=str(old),credited_source_spin_per_site=str(candidate) if candidate is not None else '',credited_source_torus_side=target,spin_per_site=str(new),pauli_per_site=str(4*new),pauli_total=str(4*new*n),best_proof='credited_external_277352_finite_fold_or_large' if changed else r['best_proof'],improvement_spin_per_site=str(new-old))
with open('square_transfer_sweep.csv','w') as f:
 wr=csv.DictWriter(f,list(rows[0]));wr.writeheader();wr.writerows(rows)
print('official instances',len(rows),'improved',sum(F(r['improvement_spin_per_site'])>0 for r in rows),'P improved',sum(r['boundary']=='P' and F(r['improvement_spin_per_site'])>0 for r in rows),'O improved',sum(r['boundary']=='O' and F(r['improvement_spin_per_site'])>0 for r in rows),'retained',[(r['id'],r['spin_per_site'],r['credited_source_spin_per_site']) for r in rows if F(r['improvement_spin_per_site'])==0]);print('all credited exact finite source floors', {k:str(v) for k,v in source.items()},'L>=24',large)
