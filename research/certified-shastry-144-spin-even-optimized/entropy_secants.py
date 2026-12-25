from fractions import Fraction as F
import json
from math import floor
p='qmbl_shastry_even_receipt/'
x=json.load(open(p+'transfer.json'))
r=json.load(open(p+'result.json'))
a=json.load(open('qmbl_shastry_even_frozen/prior_conditional_entropy.json'))['shastry']
A,blo,bhi,L,C=map(F,(a['Ahi'],a['blo'],a['bhi'],a['L'],a['finite_boundary_C']))
U=F(x['physical_upper']);old=F(x['prior_upper']);Lglob=F('-0.4584783')
N=int(r['norm_self'])+int(r['norm_cross']);H=int(r['H_self'])+int(r['H_cross'])
assert N>0 and 0<=U-F(H,2880*N)<F(1,10**9)
s=A+blo*L
assert s==F(a['entropy_upper'])
T=F(x['strict_T']);margin=L-T*s-U
assert margin>0 and margin==F(x['strict_margin']) and T*bhi<1
assert L-(T+F(1,10**9))*s<=U
M=x['finite_compatible_M_sufficient']
assert M%12==0 and M>=12 and L-T*(s+C/M)>U
assert L-T*(s+C/(M-12))<=U
# Dimensional entropy upper ln2<1 ensures equilibrium e<=U+T<0
assert U+T<0
# e>=L if class, slope positive. For mixture upper at half T use Ahi,blo and e negative.
EU=(U+T*A/2)/(1-T*blo/2)
assert F(x['conditional_weight_outside_class_zero_T'])==(L-U)/(L-Lglob)
assert F(x['conditional_weight_outside_class_half_T'])==(L-EU)/(L-Lglob)
for z in x['dimer_secants']:
 g=F(z['g']); c=(U+F(3,8))/(F(4,5)-g);d=Lglob-F(4,5)*c
 assert F(z['CNN_upper'])==c and F(z['Cdimer_lower'])==d and F(z['avg_dimer_singlet_prob_upper'])==F(1,4)-2*d
# exact numerical intervals, actual finite class scope prior even M>=12, tile multiple12.
print('strict T',T,float(T),'previous',float(F(x['prior_T'])),'finite compatible M',M)
print('conditional outside weights',float(F(x['conditional_weight_outside_class_zero_T'])),float(F(x['conditional_weight_outside_class_half_T'])))
print('zero-T dimer singlet ceilings',[float(F(z['avg_dimer_singlet_prob_upper']))for z in x['dimer_secants']])
print('alternate exact entropy and secant checks PASS')
