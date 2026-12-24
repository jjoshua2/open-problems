import json
from fractions import Fraction as Q
def integral_poly(terms,a,b):
 return sum(c*(b**(p+1)-a**(p+1))/(p+1) for p,c in terms.items())
def cross_energy(r,t):
 a=min(r,t);v=3/r**3*integral_poly({2:Q(3,2)/t,4:-1/(2*t**3)},Q(0),a)
 if r>t:v+=3/r**3*integral_poly({1:Q(1)},t,r)
 return v
rows=json.load(open('registry.json'))['certificates']
for row in rows:
 c=[tuple(map(Q,s.split(':'))) for s in row['split'].split(';')]
 assert all(a>0 and b>=0 for a,b in c) and sum(b for a,b in c)==1
 css=sum(w*v*cross_energy(a,b) for a,w in c for b,v in c)/2
 cb=sum(w*3/a**3*integral_poly({4:Q(1,2)},Q(0),a) for a,w in c)
 d=row['finite_norm_and_tail'];assert css==Q(d['self_exact']) and cb==Q(d['background_exact']);assert css+cb>=Q(9,10)
 print(row['id'],'exact charge self/background',css,cb)
print(len(rows),'positive charge mixtures independently verified')
