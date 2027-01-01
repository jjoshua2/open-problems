from fractions import Fraction as F
from pathlib import Path
import json,sys
j=json.loads(Path(sys.argv[1]).read_bytes(),parse_float=F,parse_int=F)
for k in 'abcdpolt':j[k]=[F(x) for x in j[k]]
i=max(range(len(j['p'])),key=lambda i:abs(j['p'][i]));j['p'][i]=1-sum(j['p'][k] for k in range(len(j['p'])) if k!=i)
assert sum(j['p'])==1 and min(j['a']+j['b']+j['c']+j['d'])>0 and j['a']==sorted(j['a']) and j['b']==sorted(j['b']) and j['c']==sorted(j['c']) and j['eps']>0 and j['tau']>0 and j['pw']>2 and 0<j['eta']<1 and j['mu']>0 and min(j['t'])>=0 and j['l'][0]>0 and min(j['d'])>=j['c'][0]
assert all(x.numerator.bit_length()<=128 and x.denominator.bit_length()<=128 for k in 'abcdpolt' for x in j[k]) and all(j[k].numerator.bit_length()<=128 and j[k].denominator.bit_length()<=128 for k in ['eps','tau','pw','eta','mu'])
print(*(len(j[k]) for k in 'abcd'))
for k in 'abcdpolt':print(' '.join(f'{x.numerator} {x.denominator}' for x in j[k]))
print(' '.join(f'{j[k].numerator} {j[k].denominator}' for k in ['eps','tau','pw','eta','mu']))
