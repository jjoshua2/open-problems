import json,hashlib
from pathlib import Path
p=Path('../ap16_partial_displacement_rank7_selected')
s=json.load(open('independent-score.json'));a=json.load(open(p/'score.json'))
for k in ('N','M0','M1','exactLower','exactUpper','upperTicks','trueGainLower','directedGainTicks','J'):assert s[k]==a[k],k
assert s['K']==a['commonHopDen']
ca=json.load(open(p/'candidate.json'))
print('author candidate keys',list(ca))
b=hashlib.sha256();n=0
with open('B7.tsv','rb') as f,open(p/'B7.tsv','rb') as g:
 while chunk:=f.read(2**22):
  v=chunk.replace(b'\t',b' ')
  assert v==g.read(len(v))
  b.update(v);n+=len(v)
 assert not g.read(1)
assert b.hexdigest()=='1090b6ce7adf3f867f241c4f444da7471155caad13e5b003da4c3799e4148dff'
print('exact all B7 bytes, normalized whitespace',n,b.hexdigest())
print('exact final score/N/M0/M1/full rational endpoints and gains match')
