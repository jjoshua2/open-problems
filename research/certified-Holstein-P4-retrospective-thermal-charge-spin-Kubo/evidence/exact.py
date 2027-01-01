from fractions import Fraction as F
from math import factorial
from pathlib import Path
import hashlib,json
from decimal import Decimal,localcontext
p=Path(__file__).resolve().parent/'sources'
pins={'source.json':'df64642fe15619252f1adb2942a7502f4156b4dc',**{x+'.md':x for x in ('e4b2a65d63cae29296efdc942d8992be5db724a2','38b4921fa4ba88705e2d561a9b7d5bab22faf8bc','92a2ea0862f3fd6e6a832631e8d2edf7612e2805','80f6d521d9af5f2b898eb1ba509575d0d9558c8b')}}
for f,w in pins.items():
 b=(p/f).read_bytes();assert hashlib.sha1(b'blob '+str(len(b)).encode()+b'\0'+b).hexdigest()==w
src=json.loads((p/'source.json').read_text(),parse_float=F); assert src['n_sites']==4 and src['boundary']=='P' and src['params']=={'t':1,'w':4,'g':2,'spinless':False,'N_up':2,'N_dn':2}
T=F('.020');g0=F('-10.291988626865');l1=F('-10.203282039047');u1=F('-10.201827785264');old_u0=F('-10.291705981569'); lspin=F('-9.061123464135')
d=u1-old_u0; d0=l1-g0; ds=lspin-u1; assert (d,d0,ds)==(F('.089878196305'),F('.088706587818'),F('1.140704321129'))
assert T-d/2<0; x=F(3,250); e=sum((50*d0)**i/F(factorial(i)) for i in range(19));assert e>1/x
rs=1/F('.996785124975')-1; p0=(1-rs)/(1+x)
assert rs==F(128595001,39871404999) and p0==F(9935702499500,10087465464747)
C=p0*(1-x)*F('68.459577968535')
S=F('4.014879145877')+32*x/ds+F(16)*rs/T
ratio=C/S
assert C==F(22401055731248269062366457,336248848824900000000000)
assert S==F(315264379694740808549044440927529867,45481483971843711923871000000000000)
assert ratio==F(766589432114593542976291880832179098590,79761888062769424562908243554665056351)
assert C>=F('66.620468172705') and S<=F('6.931708294521') and ratio>=F('9.610973996895') and 4*ratio>=F('38.44389598758')
with localcontext() as ctx:
 ctx.prec=70
 def pp(v):return dict(exact=str(v),decimal=str(Decimal(v.numerator)/Decimal(v.denominator)))
 out={k:pp(v) for k,v in dict(Tmax=T,relative_gap_d=d,ground_first_gap_d0=d0,first_spin_gap_ds=ds,tail_derivative_upper=T-d/2,exp_floor=e,excited_over_ground_upper=x,relative_tail_odds_upper=rs,ground_probability_lower=p0,chi_charge_lower=C,chi_spin_difference_upper=S,ratio_lower=ratio,physical_Sz_ratio_lower=4*ratio).items()}
 print(json.dumps(out,indent=2))
