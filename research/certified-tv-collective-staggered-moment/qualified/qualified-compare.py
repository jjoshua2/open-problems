# python -B qualified-compare.py rows.json spectral-rows.json six-budget.json
from fractions import Fraction as F
import json,sys
A,E,S=[json.load(open(p)) for p in sys.argv[1:]]
assert len(A)==90 and len(E)==len(S)==36
ceil=lambda x:F((x*10**12).__ceil__(),10**12)
out=[];k=0
for r in A:
 old=min(F(r['density']),F(r['prior']));e=None
 if r['L']==6:
  x,s=E[k],S[k];k+=1
  assert all(x[z]==s[z]for z in ('V','T','Kdeficit','old','spectral','selected','d','alpha','q'))
  assert all(r[z]==x[z]for z in ('V','T','Kdeficit'))
  p=F(x['selected']);assert 0<=p<=1
  e=(121+48*p)/324
 base=min(old,ceil(e))if e is not None else old
 dual=F(r['row_dual']);sel=min(base,dual)
 out.append(dict(L=r['L'],V=r['V'],T=r['T'],author_baseline=str(old),author_selected=r['selected'],author_strict=r['strict'],event_exact=str(e)if e is not None else None,event_outward=str(ceil(e))if e is not None else None,qualified_combined_baseline=str(base),weighted_dual=r['row_dual'],combined_selected=str(sel),strict_vs_qualified=sel<base,event_only_gain=e is not None and ceil(e)<old and dual>=ceil(e)))
assert k==36 and sum(x['author_strict']for x in out)==37 and sum(x['strict_vs_qualified']for x in out)==36
assert sum(x['event_only_gain']for x in out)==8 and sum(x['event_only_gain'] and x['V']=='10'for x in out)==7
print(json.dumps(out,separators=(',',':')))
