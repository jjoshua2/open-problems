from fractions import Fraction as F
from math import isqrt,factorial
import json,csv
from pauli import build,geometry
P=10**12
def outlo(x):return F(x.numerator*P//x.denominator,P)
def outhi(x):return -outlo(-x)
def sqrtlo(x):return F(isqrt(x.numerator*P*P//x.denominator),P)
def sqrthi(x):return sqrtlo(x)+F(1,P)
def dimer_upper(T):
 # T>=1/4: alternating lower Taylor for e^(-beta/4), n odd, and positive e^(3beta/4).
 assert T>=F(1,4)
 x=1/(4*T)
 z=sum((3*x)**k/F(factorial(k)) for k in range(17))+3*sum((-x)**k/F(factorial(k))for k in range(16))
 assert z>4
 y=(z-4)/(z+4)
 logl=2*sum(y**(2*k+1)/F(2*k+1)for k in range(10))
 return -T*logl/2
L={x['instance']:F(x['physical_lower_exact'])for x in csv.DictReader(open('active_lower_extract.csv'))}
A='Heisenberg/triangular_144_P';B='J1J2/triangular_400_P_0.125';u=F(-149487786985,310235449024)
uw=F(json.load(open('weighted_prior_chain_rows.json'))['rows'][-1]['site'])
assert L[A]<=u<0 and L[B]<=uw<0
# Exact literal P12 rotations and perfect matching.
pts,E,inc=geometry(12);N=len(pts);ix={p:i for i,p in enumerate(pts)}
es=set(E)
for mode in ['rotation','inversion']:
 p=[ix[((-y)%12,(x+y)%12)]if mode=='rotation' else ix[((-x)%12,(-y)%12)]for x,y in pts]
 assert len(set(p))==N and set(tuple(sorted((p[i],p[j])))for i,j in E)==es
match=[tuple(sorted((ix[x,y],ix[x+1,y])))for x in range(0,12,2)for y in range(12)]
assert len(match)==N//2 and len(set(i for e in match for i in e))==N and all(e in es for e in match)
modes={m:build(m) for m in ('K','M')}
# Exact sublattice-spin upper, SU2 invariant: K three groups each spin<=24, M two groups<=36.
# K vector power=(3/2)sum T_a²-(1/2)T_tot²; M=2sum T_a²-T_tot².
S_U={'K':F(3,2)*3*24*25/(3*N),'M':F(2)*2*36*37/(3*N)}
rows=[];contr=[]
for T in map(F,['.01','.025','.05','.1','.2','.5','1','2','4','8']):
 eu=min(F(0),u+F(7,10)*T)
 du=dimer_upper(T)if T>=F(1,4)else None
 if du is not None:eu=min(eu,du)
 assert L[A]<=eu<0
 for mode,k in [('K',F(2)),('M',F(16,9))]:
  fl,fu=-k*eu,-k*L[A];M=F(modes[mode]['M3_U'])
  s=sqrtlo(fl**3/(4*M));ch=outlo(fl**2/M)
  gl=[outlo(fl**2/(M+fl*(F(44,7)*T*i)**2)) for i in range(1,9)]
  gu=[outhi(fu/(6*T*i)**2) for i in range(1,9)]
  cu=outhi(S_U[mode]/T-2*sum(gl))
  assert 0<ch<=cu
  rows.append({'T':str(T),'mode':mode,'e':[str(L[A]),str(eu)],'pure_trial_thermal_U':str(u+F(7,10)*T),'dimer_thermal_U':str(du)if du is not None else None,'F':[str(outlo(fl)),str(outhi(fu))],'M3_U':str(M),'S':[str(s),str(S_U[mode])],'chi':[str(ch),str(cu)],'G1_8_L':list(map(str,gl)),'G1_8_U':list(map(str,gu)),'band_cutoff_sq':str(2*M/fl),'band_mass_L':str(fl/2)})
 q,r=rows[-2:]
 delta=-2*eu/9;M=F(modes['K']['M3_U']);cut=2*M/delta
 x=cut/(36*T*T);n=isqrt(x.numerator//x.denominator)
 while 36*T*T*n*n<cut:n+=1
 assert n>0
 static=[F(q['chi'][0])-F(r['chi'][1]),F(q['chi'][1])-F(r['chi'][0])]
 contr.append({'T':str(T),'F_K_minus_M_L':str(delta),'F_ratio':'9/8','difference_band_cutoff_sq':str(cut),'difference_band_and_nu2G_L':str(delta/2),'Matsubara_min_index':n,'static_chi_K_minus_M':list(map(str,static))})
# Weighted control nearest K mesh: q1=7/20 q2=-7/20. reciprocal metric x²+y²-xy.
d=[]
for i in range(-20,21):
 for j in range(-20,21):
  x,y=F(i,20)-F(1,3),F(j,20)+F(1,3)
  d.append((x*x+y*y-x*y,i,j))
assert min(t[0]for t in d)==F(1,1200)
assert (F(1,1200),7,-7) in d
# cos(126deg)=-sqrt((5-sqrt5)/8); cos(252deg)=-(sqrt5-1)/4; cos18=sqrt((5+sqrt5)/8).
root5=(sqrtlo(F(5)),sqrthi(F(5)))
a=(sqrtlo((5-root5[1])/8),sqrthi((5-root5[0])/8))
b=((root5[0]-1)/4,(root5[1]-1)/4)
c=(sqrtlo((5+root5[0])/8),sqrthi((5+root5[1])/8))
g1=(3+2*a[0]+b[0],3+2*a[1]+b[1]);g2=(2-2*c[1],2-2*c[0])
assert F('4.48')<g1[0]<=g1[1]<F('4.49') and F('.097')<g2[0]<=g2[1]<F('.099')
# Both algebraic contrasts feasible with only the audited weighted total E interval and local component ranges.
# Not claims these component pairs are physically realizable, merely limits of the chosen relaxation.
non=[]
for e1,e2 in [(F('-.49'),F(0)),(F('-.415'),F('-.55'))]:
 j=F(1,8);e=e1+j*e2
 assert L[B]<=e<=uw and -F(9,4)<=e1<=F(3,4) and -F(9,4)<=e2<=F(3,4)
 vals=[-F(4,9)*((x-4)*e1+j*(y-4)*e2)for x in g1 for y in g2]
 non.append({'e1':str(e1),'e2':str(e2),'e':str(e),'F_nearK_minus_M':[str(outlo(min(vals))),str(outhi(max(vals)))]})
assert F(non[0]['F_nearK_minus_M'][0])>0 and F(non[1]['F_nearK_minus_M'][1])<0
out={'modes':modes,'rows':rows,'contrast':contr,'weighted_nonwin':{'actual':B,'U':str(uw),'L':str(L[B]),'q_nearK':'(7,-7)/20','q_K_absent':True,'g1':list(map(str,g1)),'g2':list(map(str,g2)),'relaxation_witnesses':non}}
json.dump(out,open('rows.json','w'),indent=2)
print('20 mode rows 20 positive F chi G. 10 strict K:M fsum 9:8, finite-band and high-frequency contrasts; static wins',sum(F(x['static_chi_K_minus_M'][0])>0 or F(x['static_chi_K_minus_M'][1])<0 for x in contr))
print('dimer rescues at T≥1',sum(F(x['pure_trial_thermal_U'])>=0 and F(x['e'][1])<0 for x in rows))
print('exact moment',[(m,x['M3_U'],x['naive_U'])for m,x in modes.items()])
for x in contr:print(x)
print('weighted nonwin',non)
