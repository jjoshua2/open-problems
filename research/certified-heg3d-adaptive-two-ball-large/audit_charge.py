"""Independent Gauss-law polynomial integration of nested uniform sphere Coulomb energy."""
import json
from fractions import Fraction as Q
def integral_poly(terms,a,b):
 return sum(c*(b**(p+1)-a**(p+1))/(p+1) for p,c in terms.items())
def cross_energy(r,t):
 # 1/r electrostatic two-sphere interaction through spherical outer/inner potential.
 # Integrate radial density 3 x^2/r^3 against phi_t(x) in two pieces.
 a=min(r,t)
 v=3/r**3*integral_poly({2:Q(3,2)/t,4:-1/(2*t**3)},Q(0),a)
 if r>t:v+=3/r**3*integral_poly({1:Q(1)},t,r)
 return v
rows=json.load(open('registry.json'))['certificates']
for row in rows:
 r,w,l=map(Q,row['split'].split(':')); charges=[(r*l,w),(l,1-w)]
 assert all(a>0 and b>=0 for a,b in charges) and sum(b for a,b in charges)==1
 css=sum(w*v*cross_energy(a,b) for a,w in charges for b,v in charges)/2
 cb=sum(w*3/a**3*integral_poly({4:Q(1,2)},Q(0),a) for a,w in charges)
 d=row['finite_norm_and_tail']
 assert css==Q(d['self_exact']) and cb==Q(d['background_exact'])
 assert css+cb>=Q(9,10)
 print(row['id'],row['split'],'exact charge self/background',css,cb)
print(len(rows),'positive charge mixtures independently verified')
