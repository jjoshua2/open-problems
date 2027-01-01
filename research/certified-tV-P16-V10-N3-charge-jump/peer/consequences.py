from fractions import Fraction as F
from decimal import Decimal, localcontext
import json
assert json.load(open('CERTIFICATE.json'))['status']=='PASS'
E4=(F('-6.024374478504'),F('-6.024374478503'));E8=(F('-1.057894059911091'),F('-1.057894059911090'))
mu=((E8[0]-E4[1])/4,(E8[1]-E4[0])/4); assert F('1.23')<mu[0]<mu[1]<F('1.25')
# Pauli free one-particle spectral multiset on the torus from exact cosines.
c=[1,0,-1,0];s=sorted(-2*(x+y) for x in c for y in c);assert s[:5]==[-4,-2,-2,-2,-2]
L={0:F(0),1:F(s[0]),2:F(sum(s[:2])),3:F(-181,25)}
margin={n:l-E4[1]+(4-n)*F('1.23') for n,l in L.items()};assert all(x>0 for x in margin.values())
N3=L[3]-E4[1]+mu[0]; assert N3>0
# Recompute already-proved chord and Hall-Post exclusion constants (not new eigensolves).
l5=F('-4.052055274411');l6=F('-1.815449248229');l7=7*l6/6
ex={5:l5-F(3,4)*E4[1],6:l6-E4[1]/2,7:l7-E4[1]/4-3*E8[1]/4};assert all(x>0 for x in ex.values()); assert ex[7]==F(217788049950281,1200000000000000)
# For mu<20 PH of any N<8 has strictly greater Omega at same mu; for mu>mu*, lower-number gaps rise with slope 8-N. Reflection maps mu to 40-mu.
right=(40-mu[1],40-mu[0]);width=right[0]-mu[1]; assert width>F('27.2')
leftgap=mu[0]-F('1.23');rightgap=F('38.77')-right[1]; assert leftgap==rightgap
with localcontext() as ctx:
 ctx.prec=60
 def p(f):return {'fraction':str(f),'decimal':str(Decimal(f.numerator)/Decimal(f.denominator))}
 out={'left_crossing':[p(x) for x in mu],'crossing_interval_width':p(mu[1]-mu[0]),'right_crossing':[p(x) for x in right],'N0_3_margins_neighborhood':{n:p(x) for n,x in margin.items()},'N3_margin_at_crossing':p(N3),'inherited_chord_margins':{n:p(x) for n,x in ex.items()},'guaranteed_open_N4_N12_neighborhood_width':p(leftgap),'guaranteed_half_plateau_width':p(width),'plateau_improvement_over_prior_width27_2':p(width-F('27.2')),'result':'For each fixed finite model, N4 only at [1.23,mu*), exactly N4,N8 coexist at mu*, unique N8 number sector on (mu*,40-mu*), exactly N8,N12 coexist at right, N12 only just above right to 38.77; no bulk claim.'}
print(json.dumps(out,indent=2))
