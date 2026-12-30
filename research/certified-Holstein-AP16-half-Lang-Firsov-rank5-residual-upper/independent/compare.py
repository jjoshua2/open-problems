from fractions import Fraction as F
from pathlib import Path
import hashlib,json
A=Path('../ap16_partial_displacement_rank5')
p=json.load(open('independent-score.json'));m=json.load(open('moments.json'));cs=json.load(open('census.json'))
a=json.loads((A/'moments.json').read_text());c=json.loads((A/'candidate.json').read_text());o=json.loads((A/'score.json').read_text())
assert m['L']==a['L']==c['L']
for x,y in [('N1','N'),('cross0','M0'),('cross1','M1')]:assert m[x]==a['cross'][y]
for x,y in [('reverse0','M0'),('reverse1','M1')]:assert m[x]==a['reverse'][y]
for x,y in [('N1','N'),('self0','M0'),('self1','M1')]:assert m[x]==a['self'][y]
for x,y in [('B_to_parent','cross'),('parent_to_B','reverse'),('B_to_B','self')]:
 for b,d in [('hop','hop'),('phonon','ons'),('physicalHop','phop'),('physicalPhonon','pons')]:assert cs[x][b]==a[y][d]
assert c['N']==[p['N0'],p['N1']] and c['M0']==[p['T00_0'],p['T01_0'],p['T11_0']] and c['M1']==[p['T00_1'],p['T01_1'],p['T11_1']]
assert c['D']==p['candidate']['D'] and c['k']==p['candidate']['k'] and c['rootLowerTick']==p['candidate']['lo'] and c['rootUpperTick']==p['candidate']['hi']
z=json.load(open('exponent.json'));zh=F(z['zhat_num'],z['zhat_den']);assert zh==F(c['zhat'])
N0,N1=map(int,c['N']);m0=list(map(int,c['M0']));m1=list(map(int,c['M1']))
aa,bb,dd=[F(x,2)+zh*F(y,c['L']**2) for x,y in zip(m0,m1)]
f=lambda t:bb*N0+(dd*N0-aa*N1)*t-bb*N1*t*t
D=c['D'];lo,hi=c['rootLowerTick'],c['rootUpperTick']
assert f(F(lo,D))==F(c['rootLowerSign']) and f(F(hi,D))==F(c['rootUpperSign']) and f(F(lo+hi,2*D))==F(c['midpointSign'])
# Independent B serialization uses tabs vs author spaces; compare every byte after normalization.
hs=hashlib.sha256();ha=hashlib.sha256()
with open('B.tsv','rb') as x,open(A/'B.tsv','rb') as y:
 while True:
  a0=x.read(1<<20);b0=y.read(1<<20)
  assert a0.replace(b'\t',b' ')==b0
  if not a0:break
  hs.update(a0.replace(b'\t',b' '));ha.update(b0)
assert hs.hexdigest()==ha.hexdigest()==c['Bsha']
print('B all rows exact, normalized canonical author hash',hs.hexdigest(),'independent tab hash',p['candidate']['B_sha'])
print('all Gram moments, physical/representative directed counts, exact root signs, midpoint/tie match')
print('author score keys',list(o.keys()))
print({k:str(o[k])[:120] for k in o if 'Ticks' in k or 'primary' in k or 'secondary' in k})
for k in ('N','M0','M1','L','exactLower','exactUpper','upperTicks','trueGainLower','directedGainTicks'):assert p[k]==o[k]
assert p['primary']==o['material'] and p['secondary']==o['strictSecondary']
assert z['lower']==o['expLower'] and z['upper']==o['expUpper']
print('Full arbitrary rational physical interval and raw/directed material/secondary gates byte/value agree')
