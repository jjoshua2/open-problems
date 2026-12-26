from fractions import Fraction as F
from mpmath import iv
import json,sys
iv.dps=65
def v(x):x=F(x);return iv.mpf(x.numerator)/x.denominator
def lo(x):
 s,m,e,b=x._mpi_[0];return F((-1 if s else 1)*m*2**max(e,0),2**max(-e,0))
def floor(x):return F((x*10**12).__floor__(),10**12)
def ceil(x):return F((x*10**12).__ceil__(),10**12)
rows=json.loads(sys.argv[1]);out=[]
for r in rows:
 g=F(r['E1lower'])-F(r['Utotal']);assert g>0
 f0,f1=map(F,r['free_fidelity_interval']);m0,m1=map(F,r['M2interval']);Mmax=F(25,64)
 for T in map(F,['0','.01','.025','.05','.1','.2','.5','1']):
  mass=lo(1/(1+4367*iv.exp(-v(g/T))))if T else F(1)
  out.append(dict(V=r['V'],T=str(T),ground_mass_floor12=str(floor(mass)),free_fidelity=[str(floor(mass*f0)),str(ceil(mass*f1+1-mass))],M2=[str(floor(mass*m0)),str(ceil(mass*m1+(1-mass)*Mmax))]))
print(json.dumps(out,separators=(',',':')))
