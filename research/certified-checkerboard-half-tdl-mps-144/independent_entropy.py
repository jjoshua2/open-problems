import json,hashlib
from pathlib import Path
from fractions import Fraction as F
p=Path('qmbl_checkerboard_half_generic_receipt')
source=Path('qmbl_conditional_entropy/checkerboard_certified.json')
a=json.loads((p/'prior_conditional_entropy.json').read_text());b=json.loads(source.read_text());assert a==b
r=json.loads((p/'result.json').read_text());old=F(a['U']);L=F(a['L']);n=int(r['norm_self'])+int(r['norm_cross']);h=int(r['H_self'])+int(r['H_cross'])
assert n>0 and r['N']==144 and r['internal']==384 and r['crossing']==48
e=F(h,4*144*n);U=F(-(-e.numerator*10**9//e.denominator),10**9)
assert U==F(r['physical_upper']) and 4*U==F(r['raw_upper']) and U<old
Alo,Ahi,blo,bhi=map(F,(a['mixed_A_lower'],a['mixed_A_upper'],a['mixed_b_lower'],a['mixed_b_upper']))
s=F(a['mixed_entropy_upper'])
assert s>=Ahi+blo*L and Alo<=Ahi and 0<blo<=bhi
# s<=A+b e class free-energy inequality f>=(1-T*b)e−T*A increasing in e.
# Uniformly valid class entropy at L via Ahi+blo*L since negative L.
q=(L-U)/s*10**9
T=F((q.numerator-1)//q.denominator,10**9)
m=L-U-T*s;assert 0<T and T*bhi<1 and m>0 and L-U-(T+F(1,10**9))*s<=0
oldT=F(a['mixed_strict_T']);T2=T/2
def ex(t):
 assert U+t*Ahi<0 and 1-t*blo>0
 return (U+t*Ahi)/(1-t*blo)-L
C=F(a['finite_boundary_C']);q=T*C/m;M=12*(q//12+1)
assert L-U-T*(s+C/M)>0 and L-U-T*(s+C/(M-12))<=0
out=json.loads((p/'transfer.json').read_text())
assert T==F(out['strict_T']) and m==F(out['strict_margin']) and M==out['finite_compatible_M_sufficient']
assert ex(oldT)==F(out['interplaquette_exchange_upper_at_old_T']) and ex(T2)==F(out['interplaquette_exchange_upper_at_half_new_T'])
assert ex(oldT)<0 and ex(T2)<0
print('prior conditional source exact JSON byte-equivalent semantics PASS')
print('U',U,'QMBL raw',4*U,'gain',old-U,'TDL strict threshold',T,'margin',m,'finite M multiple12',M)
print('interplaquette negative caps',ex(oldT),ex(T2),'PASS')
