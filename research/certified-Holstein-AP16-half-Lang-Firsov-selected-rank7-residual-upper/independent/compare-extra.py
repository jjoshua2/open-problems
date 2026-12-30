import json
from fractions import Fraction as F
from pathlib import Path
p=Path('../ap16_partial_displacement_rank7_selected')
m=json.load(open('moments.json'));a=json.load(open(p/'moments.json'))
for i,n in enumerate(('q4','B5','B6')):
 for k in (0,1):assert m[n+f'cross{k}']==a['cross'][i][f'M{k}']==m[n+f'reverse{k}']==a['reverse'][i][f'M{k}']
 assert m['N1']==a['cross'][i]['N']
assert m['N1']==a['self']['N'] and m['self0']==a['self']['M0'] and m['self1']==a['self']['M1']
s=json.load(open('candidate.json'));t=json.load(open(p/'candidate.json'))
for k in ('D','k5','k6','k7'):assert s[k]==t[k]
assert s['midpointSign']==(F(t['midpointSign'])>0)-(F(t['midpointSign'])<0)
assert F(s['midpointValue'])==F(t['midpointSign'])
assert F(s['rootLowerSign'])==F(t['rootLowerSign']) and F(s['rootUpperSign'])==F(t['rootUpperSign'])
assert s['lo']==t['rootLowerTick'] and s['hi']==t['rootUpperTick']
print('all individual cross/reverse/self moments and candidate root bracket/tie exact fractions agree')
