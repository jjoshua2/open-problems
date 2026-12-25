from pathlib import Path
from fractions import Fraction as F
import hashlib,json
p=Path('qmbl_hubbard_doublon_transfer_final')
records=json.loads((p/'derived.json').read_text())
rows=json.loads((p/'registry_rows.json').read_text())['rows']
# Parse audited ledger using exact positional patterns, independently.
bounds={}
def frac(s):return F(s.strip().replace('−','-').split('=')[0])
for raw in rows:
 fields=[f.strip()for f in raw.strip('|').split('|')]
 id=fields[0];n,U=map(F,id.split('_')[-2:]);r=bounds.setdefault((n,U),[None,None])
 lo=frac(fields[1]);r[0]=lo if r[0] is None else max(lo,r[0]);src=(p/'official'/f"{id.split('/')[1]}.json").read_bytes()
 blob=hashlib.sha1(f'blob {len(src)}\0'.encode()+src).hexdigest();assert blob in fields
 j=json.loads(src);assert j['instance_id']==id and j['model']=='Hubbard' and j['n_sites']=='inf' and j['boundary']=='TDL' and j['lattice']=='square'
 assert F(str(j['params']['U']))==U and F(str(j['params']['n']))==n
 if fields[-1]==blob:
  x=frac(fields[2])
  if U in (4,8) and n in (F(3,4),F(4,5),F(7,8)) and len(fields)==5:x=min(x,frac(fields[3]))
  r[1]=x if r[1] is None else min(x,r[1])
# All supporting chords from directly checked local k floors.
lines={(F(0),F(-4)),(F(-4),F(4))}
for f in p.glob('*4_*.json'):
 d=json.loads(f.read_text());v=list(map(F,d['sectors']));z=d['z']
 if len(v)==9:v+=v[-2::-1]
 for vals in [v,v[::-1]]:
  for k in range(16):
   for j in range(k+1,17):
    b=16*(vals[j]-vals[k])/(j-k)/z;a=vals[k]/z-b*k/16
    if all(a+b*F(i,16)<=l/z for i,l in enumerate(vals)):lines.add((a,b))
free={F(r['n']):F(r['lower'])for r in json.loads((p/'kinetic_floors.json').read_text())};free[F(1)]=F(-81057,50000)
def R(row,k):return F(row[k])
D={}
for r in records:
 n,U=R(r,'density'),R(r,'U');E=R(r,'upper');assert bounds[n,U]==[R(r,'lower'),E]
 a,b=R(r,'line_intercept'),R(r,'line_slope');k=a+b*(1-n);assert (a,b)in lines
 assert max(x+y*(1-n)for x,y in lines)==R(r,'hcb_no_double')
 assert r['strict_hcb_exclusion']==(R(r,'hcb_no_double')>E)
 d=R(r,'improved_D');assert d>=0
 if d:
  rhs=k-E+min(U+2*b,0)*d
  if r['penalty']=='improved':
   assert 4*n+k+min(2*b-8,0)*d>=8*d
   rad=32*d*(4*n+k+max(2*b-8,0)*d)
  else:rad=128*n*d
  assert rhs>0 and rhs**2>rad>=0
 dlo=max([F(0)]+[(l-E)/(v-U)for (m,v),(l,_)in bounds.items() if n==m and v>U])
 dhi=min([n*n/4,(E-free[n])/U]+[(E-l)/(U-v)for (m,v),(l,_)in bounds.items() if n==m and v<U])
 assert dlo==R(r,'secant_D_lower');D[n,U]=max(dlo,d),dhi
print('PASS all exact projected exclusions, line selection, strict positive D thresholds and secants',len(records),'distinct lines',len(lines))
for r in records:
 n,U=R(r,'density'),R(r,'U')
 lo=max(a for (m,v),(a,b)in D.items()if m==n and v>=U)
 hi=min(b for (m,v),(a,b)in D.items()if m==n and v<=U)
 assert (lo,hi)==(R(r,'D_lower'),R(r,'D_upper'))
 assert 0<=lo<=hi<=n/2
 assert R(r,'single_min')==n-2*hi and R(r,'single_max')==n-2*lo
 assert R(r,'empty_min')==1-n+lo and R(r,'empty_max')==1-n+hi
 assert R(r,'charge_variance_upper')==n*(1-n)+2*hi and R(r,'onsite_pair_normalized_upper')==hi
print('PASS all monotone transfers/local observables',len(records),'strict D',sum(R(r,'D_lower')>0 for r in records))
