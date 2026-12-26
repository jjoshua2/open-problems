from fractions import Fraction as F
from math import isqrt
import json
from pathlib import Path
S=10**40
def su(x):return F(isqrt(x.numerator*S*S//x.denominator)+1,S)
def sl(x):return F(isqrt(x.numerator*S*S//x.denominator),S)
def up(x,T=10**12):return F(-((-x.numerator*T)//x.denominator),T)
def down(x):return -up(-x)
def minimum(E,Q,A,B,sign):
 C=Q-A*E;disc=C*C+4*A*B*B
 assert A>0 and disc>0
 s=su(disc) if sign=='lower' else sl(disc)
 return E+(C-s)/(2*A)
d=json.loads(Path('subspace_inputs.json').read_text())
O={x['L']:x for x in d['old']};out=[]
for p in d['pairs']:
 L1,L2=p['L1'],p['L2'];A,Qlo,Qhi,Ehi,eps,trial=map(F,[p[k]for k in ('A','Qlo','Qhi','E0hi','eps','oldU')]);B=-A
 Elo=F(O[L1]['lower_total'])+F(O[L2]['lower_total'])
 assert Ehi==F(O[L1]['upper_total'])+F(O[L2]['upper_total']) and Qlo<=Qhi and Elo<=Ehi
 lo=minimum(Elo,Qlo,A,B,'lower')
 hi=minimum(Ehi,Qhi,A,B,'upper')
 assert lo<=hi<=trial
 # PSD certificate at lower via determinant, negative determinant upper ensures eigenvalue below upper.
 # G=diag(1,A), H00=E, H11=Q, H01=B.
 assert Elo-lo>=0 and Qlo-A*lo>=0 and (Elo-lo)*(Qlo-A*lo)-B*B>=0
 assert Ehi-hi>0 and (Ehi-hi)*(Qhi-A*hi)-B*B<=0
 assert trial==(Ehi+2*eps*B+eps*eps*Qhi)/(1+eps*eps*A)
 out.append(dict(L1=L1,L2=L2,A=str(A),E0lo=str(Elo),E0hi=str(Ehi),Qlo=str(Qlo),Qhi=str(Qhi),lambda_lo=str(lo),lambda_hi=str(hi),lambda_per_site=[str(down(lo/(L1+L2))),str(up(hi/(L1+L2)))],old_rational_upper=str(trial),trial_above_certified_lower=str(up(trial-lo,10**18))))
p,r=out
L32=2*F(p['lambda_lo'])+F(r['lambda_lo']);U32=2*F(p['lambda_hi'])+F(r['lambda_hi'])
L504=42*F(p['lambda_lo']);U504=42*F(p['lambda_hi'])
rows=[]
for label,N,lo,hi,degree in [('AP32',32,L32,U32,8),('O32',32,L32,U32,8),('AP504',504,L504,U504,2**42)]:
 rows.append(dict(label=label,N=N,dimension=str(degree),restricted_per_site=[str(down(lo/N)),str(up(hi/N))],restricted_total=[str(down(lo)),str(up(hi))]))
assert dict(pairs=out,rows=rows)==json.loads(Path('subspace_results.json').read_text())
print('all exact local 2x2 determinant brackets and three finite product eigenvalue intervals PASS')
