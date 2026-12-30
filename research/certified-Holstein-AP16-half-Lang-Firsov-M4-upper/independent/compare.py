from pathlib import Path
import json
A=Path('../ap16_partial_displacement_m4')
assert json.load(open('moments.json'))==json.load(open(A/'moments.json'))
a=json.load(open('census.json'));b=json.load(open(A/'preflight.json'))
for k in a:assert a[k]==b[k],k
assert json.load(open('overlaps.json'))==json.load(open(A/'overlaps.json'))
p=json.load(open('independent-score.json'));q=json.load(open(A/'score.json'))
for k in p:assert p[k]==q[k],k
print('All physical census, all rankwise N/M0/M1, exact Weyl table, directed exp interval, prior raw and directed gain gates match')
