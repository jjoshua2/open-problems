from pathlib import Path
import json
from fractions import Fraction as F
a=Path('../hh_AP504_K5_ratio_author')
for s in ['22','23']:
 auth={int(x.split()[0]):list(map(int,x.split()[:-1])) for x in (a/s/'ratios.tsv').read_text().splitlines()[1:]}
 rows={int(x.split()[0]):list(map(int,x.split())) for x in Path(s+'/rows.tsv').read_text().splitlines()}
 ratios={int(x.split()[0]):list(map(int,x.split())) for x in Path(s+'/ratio.tsv').read_text().splitlines()}
 assert len(auth)==len(rows)==len(ratios)==100
 for e,(_,u,d,n,bad,margin,arg,rn,rd,ra,rt) in auth.items():
    assert [e,u,d,margin,arg,bad]==rows[e][:-1]
    assert [e,u,d,rn,rd,ra,rt,n]==ratios[e]
print('all 200 old margins, exact min ratio numerators/denominators, ties, ticks, counts matched')
c=[tuple(map(int,x.split())) for x in Path('costs.tsv').read_text().splitlines()]
ac=[tuple(map(int,x.split())) for x in (a/'global-costs.tsv').read_text().splitlines()]
assert len(c)==len(ac)==1024 and all(x[1:]==y for x,y in zip(c,ac))
print('1024×4 exact weight arrays matched')
auth=json.loads((a/'result.json').read_text());own=json.loads(Path('score.json').read_text())
for o in own['rows']:
 z=o['z']; au=auth['paths'][str(z)]
 assert o['cost']==au['raw'] and o['total']==au['total'] and [o['up'],o['dn']]==au['counts']
 w=au['witness']; total=0
 assert len(w)==504
 for j in range(504):
  v=int(''.join(w[(j+k)%504] for k in range(5)),4);total+=c[v][z+1]
 assert total==o['cost']
 assert sum(int(x)&1 for x in w)==o['up'] and sum(int(x)>>1 for x in w)==o['dn']
 assert own['alternating'][z][1]==au['literal_alternating_raw']
assert own['gain']==auth['gain'] and own['gainPerSite']==auth['gain_per_site'] and own['materialPASS']==auth['material']
print('all four exact global minima and literal costs/charge controls matched, gain and material PASS')
