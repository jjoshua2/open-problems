from fractions import Fraction as F
from math import isqrt
import json
from flint import arb,ctx
ctx.prec=260
P=10**12
def fl(x):return F((x*P).__floor__(),P)
def ce(x):return F((x*P).__ceil__(),P)
def sqlo(x):return F(isqrt((x*P*P).__floor__()),P)
def squp(x):
 r=sqlo(x);return r if r*r==x else r+F(1,P)
def ai(x):x=F(x);return arb(x.numerator)/arb(x.denominator)
def spectral(T,a,b,M,s,u):
 if M==0:b=F(0)
 if a:s=max(s,sqlo(a*a*a/(4*M)))
 gl=[fl(a*a/(M+a*(F(44,7)*T*j)**2))if a else F(0)for j in range(1,9)]
 gu=[ce(b/(6*T*j)**2)if M else F(0)for j in range(1,9)]
 # Independent direct quadratic formula proposal in Arb, then rational root-grid certify.
 root=(-ai(b)/4+((ai(b)/4)**2+4*ai(T)**2*ai(s)**2).sqrt())/(2*ai(T)**2)
 k=max(0,int(float(root.mid())*P))
 def pred(k):z=F(k,P);return T*T*z*z+b*z/4<=s*s
 while k and not pred(k):k-=1
 while pred(k+1):k+=1
 cl=max(F(k,P),fl(a*a/M)if a else F(0))
 cu=ce(u/T-2*sum(gl))
 assert cl<=cu and s<=u
 return dict(S=[str(fl(s)),str(ce(u))],chi=[str(cl),str(cu)],G_L=list(map(str,gl)),G_U=list(map(str,gu)),band_cutoff_sq=str(2*M/a)if a else None,band_weight_L=str(a/2))
prior=json.load(open('prior_tv_rows.json'))['rows'];flags=json.load(open('regression_tv_flags.json'));assert len(prior)==205
looser=improve=0
for q,r in zip(prior,flags):
 T=F(q['T']);a,b=map(F,q['F']);M=F(q['M3_U']);s,u=map(F,q['S']);z=spectral(T,a,b,M,s,u)
 assert z['S']==q['S'] and z['G_L']==q['G_j_L'][1:] and z['G_U']==q['G_j_U']
 assert z['chi']==r['recomputed_rounded_chi']
 l,h=map(F,z['chi']);ol,oh=map(F,q['chi']);assert l<=ol<=oh<=h
 looser+=z['chi']!=q['chi']
 zp,w4,V=q['active_z'],q['w4'],F(q['V'])
 t=8*squp(F(zp*w4))+2*q['z']*V*(3*zp+squp(F(w4)));assert t==F(r['tighter_M3_U'])<=M
 assert r['tighter_norm_only']==(t<M)
 improve+=t<M
assert looser==34 and improve==128
print('independent Arb root+exact integer grid 205 tV regressions, 34 static loosenings and 128 norm gains PASS')
# Heldout actual kagome energy and response independent arithmetic.
R=json.load(open('results.json'))['heldout'];L=F(-111499,250000);U=F(-3,8)
for q in R['rows']:
 T=F(q['T']);e=F(q['E'][1]);assert F(q['E'][0])==L
 if T>=F(1,4):
  x=1/(4*T);true=-(ai(T)/2)*(((3*ai(x)).exp()+3*(-ai(x)).exp())/4).log()
  if e<U+F(7,10)*T:assert (ai(e)-true).lower()>0
 assert e<=min(F(0),U+F(7,10)*T)and L<=e<0
 k=F(1)if q['mode']=='K_uniform'else F(2);a,b=map(F,q['F']);assert a==-k*e and b==-k*L
 M=F(R['moments'][q['mode']]['cap']);z=spectral(T,a,b,M,F(0),F(19,4))
 assert all(z[x]==q[x]for x in z)
for q in R['contrasts']:
 T=F(q['T']);a=next(x for x in R['rows']if x['T']==q['T']and x['mode']==q['A']);b=next(x for x in R['rows']if x['T']==q['T']and x['mode']==q['B'])
 assert q['static_diff']==[str(F(a['chi'][0])-F(b['chi'][1])),str(F(a['chi'][1])-F(b['chi'][0]))]
 d=F(q['F_diff_L']);assert d==F(a['F'][0])-F(b['F'][0])
 if d>0:
  m=F(R['moments'][q['A']]['cap']);W=2*m/d;k=q['dominance']['min_Matsubara_index'];assert F(q['dominance']['W2'])==W and F(q['dominance']['band_and_nu2G_diff_L'])==d/2 and 36*T*T*k*k>=W>36*T*T*(k-1)*(k-1)
 else:assert d==0 and q['dominance'] is None
assert len(R['rows'])==24 and len(R['contrasts'])==24 and sum(x['dominance']is not None for x in R['contrasts'])==16
print('all actual108 heldout 24 mode, 24 contrasts exact and dimer pressure Arb PASS')
# Additional exact synthetic Lehmann contact test with rational moments, directed S from Arb.
for T in (F(1,2),F(2)):
 atoms=[(0,F(3,7)),(1,F(2,3)),(3,F(1,5))]
 chi=sum(w for q,w in atoms);F0=sum(q*q*w for q,w in atoms);M=sum(q**4*w for q,w in atoms)
 s=ai(T)*ai(atoms[0][1])+sum(ai(w)*arb(q)/2*(1+2/((arb(q)/ai(T)).exp()-1))for q,w in atoms[1:])
 # Rational bracket from coarse grid; verify directly via Arb.
 sl=F(int(float(s.mid())*10**6)-1,10**6);su=sl+F(3,10**6)
 assert (s-ai(sl)).lower()>0 and (ai(su)-s).lower()>0
 z=spectral(T,F0,F0,M,sl,su);assert F(z['chi'][0])<=chi<=F(z['chi'][1])
 for i,(l,h)in enumerate(zip(z['G_L'],z['G_U']),1):
  nu2=(2*arb.pi()*ai(T)*i)**2;gg=sum(ai(w)*q*q/(q*q+nu2)for q,w in atoms)
  assert (gg-ai(F(l))).lower()>=0 and (ai(F(h))-gg).lower()>=0
print('synthetic positive spectral weights incl contact, directed χ/G calibration PASS')
