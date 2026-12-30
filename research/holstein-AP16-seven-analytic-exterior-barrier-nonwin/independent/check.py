import json
from fractions import Fraction as F
p=json.load(open('peer-certificate.json'));a=json.load(open('/tmp/ap16_seven_analytic_barrier/certificate.json'));b=json.load(open('/tmp/ap16_seven_analytic_barrier/barrier.json'))
for k in ['S_count','S_bad','S_min_key','boundary_count','boundary_bad','boundary_max','boundary_max_key','C','Mext','Mcap']:assert p[k]==a[k],(k,p[k],a[k])
assert F(int(p['S_min_num']),int(p['S_min_den']))==F(int(a['S_min_num']),int(a['S_min_den']))>0
assert F(int(p['S_min_tight_num']),int(p['S_min_tight_den']))>=F(int(p['S_min_num']),int(p['S_min_den'])) and p['S_bad_tight']==0
assert p['boundary_count']==b['oldBoundaryCount'] and p['oldBoundaryMax']==b['oldBoundaryMax'] and p['oldBoundaryMaxKey']==b['oldBoundaryMaxKey']
assert p['C']==b['C'] and p['Mext']==b['Mext'] and p['Mcap']==b['Mcap']
rows=[list(map(int,line.split())) for line in open('boundary-cap-fail.tsv').read().splitlines()[1:]]
assert len(rows)==p['boundary_bad']==364 and all(len(r)==5 and r[2]-r[3]==r[4]>0 and r[3]==p['Mcap'] for r in rows)
assert max(r[2] for r in rows)==p['boundary_max']>p['Mcap']
assert a['status']=='barrier-nonwin' and p['status']=='analytic-barrier-nonwin'
print('INDEPENDENT FULL PASS: same S4 positive, same 364 boundary cap violations, analytic hypothesis fails; no new finite/global lower')
