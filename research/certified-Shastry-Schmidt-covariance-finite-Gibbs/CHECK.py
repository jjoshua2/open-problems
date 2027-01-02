from fractions import Fraction as Q
# No new target Hamiltonian calculations. Reuse already independently certified finite uppers.
U={64:Q(-12817209,31250000),100:Q(-655736149,1562500000),144:Q(-310245383,750000000),196:Q(-1255736149,3062500000),256:Q(-430736149,1000000000),324:Q(-178995383,421875000),400:Q(-655736149,1562500000)}
g=Q(4,5); a=Q(1,2)+g*g
k=g*g/4; t=1/(2*g*g); c=-a/4-Q(1,16)/(g*g)
assert t==Q(25,32) and k==Q(4,25) and c==Q(-2449,6400)
# Coefficient identity: -a/4-t/4+k*t^2 = c+k*(t-t0)^2.
assert -2*k*t==Q(-1,4) and c+k*t*t==-a/4
# e^.7 > 2 from the first four terms, so log 2 < .7.
from math import factorial
assert sum(Q(7,10)**i/factorial(i) for i in range(4))>2
for n,u in U.items():
    assert u<c
    threshold=Q(10,7)*(c-u)
    scaled=threshold*100000; rounded=Q(scaled.numerator//scaled.denominator,100000)
    assert rounded<=threshold
    print(n,c,u,threshold,f'{float(rounded):.5f}')
def margin(g):return g/2-Q(1,8)-g*g/4-Q(1,16)/(g*g)
gmin=Q(151,200);assert 1/(2*gmin*gmin)<=1 and margin(gmin)==Q(1274799,3648160000)>0
# Analytic derivative = (1-g)/2+1/(8g^3)>0 for 0<g<=1; no numerical grid proof.
assert Q(10,7)*margin(Q(4,5))==Q(111,4480)
print('coupling margin at 151/200',margin(gmin),'universal threshold at 4/5',Q(111,4480))
