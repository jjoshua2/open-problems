"""Recheck shared-grid output against local frozen exact predecessor controls."""
from pathlib import Path
import json
from fractions import Fraction as Q
rows=json.load(open('validation_compare.json'));assert len(rows)==24
b={(d['id'],d['stretch'],d['split'],d['kernel']):Q(d['prior_frozen_floor']) for d in rows}
n=0
for l in open('validation.log'):
 if l.startswith('{'):
  d=json.loads(l)
  if 'id' in d:
   k=(d['id'],d['stretch'],d['split'],d['kernel']);assert Q(d['lower_rational'])==b[k];n+=1
assert n==24
print(n,'exact floors match preceding frozen N18')
