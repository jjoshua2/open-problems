from fractions import Fraction as F
from pathlib import Path
import hashlib,json
A=Path('../ap16_partial_displacement_rank6')
p=json.load(open('independent-score.json'));m=json.load(open('moments.json'));cs=json.load(open('census.json'))
a=json.loads((A/'moments.json').read_text());c=json.loads((A/'candidate.json').read_text());o=json.loads((A/'score.json').read_text())
assert m['L']==a['L']==c['L']
for j,lab in enumerate(('q4','B5')):
 for i in (0,1):
  assert m[f'{lab}cross{i}']==a['cross'][j][f'M{i}'] and m[f'{lab}reverse{i}']==a['reverse'][j][f'M{i}']
 assert m['N1']==a['cross'][j]['N']
 for x,y in ((f'B6_to_{lab}','cross'),(f'{lab}_to_B6','reverse')):
  for b,d in [('hop','hop'),('phonon','ons'),('physicalHop','phop'),('physicalPhonon','pons')]:assert cs[x][b]==a[y][j][d]
for x,y in [('N1','N'),('self0','M0'),('self1','M1')]:assert m[x]==a['self'][y]
for b,d in [('hop','hop'),('phonon','ons'),('physicalHop','phop'),('physicalPhonon','pons')]:assert cs['B6_to_B6'][b]==a['self'][d]
assert int(a['reverse'][0]['N'])==30*int(json.load(open('../ap16_partial_displacement_m4_peer/independent-score.json'))['N'])
assert int(a['reverse'][1]['N'])==6*int(json.load(open('../ap16_partial_displacement_rank5_peer/independent-score.json'))['N1'])
assert c['N']==[p['NQ'],p['N1']] and c['M0']==[p['TQ0'],p['C0'],p['T10']] and c['M1']==[p['TQ1'],p['C1'],p['T11']]
for k in ['D','k5','k6']:assert c[k]==p['candidate'][k]
assert c['rootLowerTick']==p['candidate']['lo'] and c['rootUpperTick']==p['candidate']['hi']
assert F(c['rootLowerSign'])==F(p['candidate']['rootLowerSign']) and F(c['rootUpperSign'])==F(p['candidate']['rootUpperSign']) and F(c['midpointSign'])==F(p['candidate']['midpointValue'])
z=json.load(open('exponent.json'));assert F(z['zhat_num'],z['zhat_den'])==F(c['zhat'])
hs=hashlib.sha256()
with open('B6.tsv','rb') as x,open(A/'B6.tsv','rb') as y:
 while True:
  a0=x.read(1<<20);b0=y.read(1<<20);assert a0.replace(b'\t',b' ')==b0
  if not a0:break
  hs.update(b0)
assert hs.hexdigest()==c['B6sha']
print('All B6 rows exact after whitespace normalization, author canonical hash',hs.hexdigest(),'own tab hash',p['candidate']['B6_sha'])
for k in ('N','M0','M1','L','exactLower','exactUpper','upperTicks','trueGainLower','directedGainTicks'):assert p[k]==o[k]
assert p['primary']==o['material'] and p['secondary']==o['strictSecondary'] and z['lower']==o['expLower'] and z['upper']==o['expUpper']
print('Complete split Gram, reverse raw norm controls, all literal counts, root signs, true Weyl interval and gates match')
