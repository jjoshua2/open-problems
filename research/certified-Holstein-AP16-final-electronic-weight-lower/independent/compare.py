import json
from pathlib import Path
from fractions import Fraction as F
A=Path('../ap16_coherent_qfinal_author')
p=json.loads(Path('independent-result.json').read_text());r=json.loads((A/'result.json').read_text())
for a,b in [('rho','rho'),('max_rep','global_s'),('max_labels','global_k'),('unrounded_lower','exact_lower'),('directed_lower','outward_lower'),('primary','primary'),('secondary','secondary')]:assert p[a]==r[b],(a,b)
assert r['full_infinite'] and r['no_spectral_pole']
assert json.loads(Path('curvature.json').read_text())==json.loads((A/'curvature.json').read_text())
assert json.loads(Path('base-factors.json').read_text())==json.loads((A/'base-factors.json').read_text())
w=json.loads((A/'round01-factors.json').read_text());assert p['scale']==w['M']
assert [p['unary'][str(k)] for k in range(-8,9)]==w['unary']
assert [p['edge'][str(k)] for k in range(-16,17)]==w['edge']
assert [[p['pair'][f'{k},{l}'] for l in range(-8,9)] for k in range(-8,9)]==w['delta']
assert [[p['quartic'][f'{k},{l}'] for l in range(-8,9)] for k in range(-8,9)]==w['g']
assert F(int(w['alpha_interp']),int(w['M']))==F(p['interpolation_included'])
a=[l.split('\t') for l in (A/'round01-rows.tsv').read_text().splitlines()]
b=[l.split('\t') for l in Path('rows.tsv').read_text().splitlines()]
assert len(a)==len(b)==257
for old,new in zip(a,b):
 assert old[:3]==[new[0],new[3],new[4]] and old[3:19]==new[5].split(',') and old[19:]==new[6:]
print('Every final exact numerator/ratio/lex label/affine coefficient, curvature, directed factor and gate matched')
