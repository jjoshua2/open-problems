from fractions import Fraction as F
from itertools import combinations
from math import isqrt
import csv,json
from moment import moments
from pauli import build,cap
P=10**12
def outlo(x):return F(x.numerator*P//x.denominator,P)
def outhi(x):return -outlo(-x)
def sqrtlo(x):return F(isqrt(x.numerator*P*P//x.denominator),P)
def read(p):return json.load(open(p))
rows=list(csv.DictReader(open('active_lower_extract.csv')))
L={F(x['instance'].split('_')[-1]):F(x['physical_lower_exact'])for x in rows}
assert len(L)==15 and all(x['storage_per_physical_factor']=='256' for x in rows)
P04=read('prior_04_rows.json');P055=read('prior_055_rows.json')
U={j:min(F(p['NN'])+j*F(p['NNN']) for p in (P04,P055))for j in L}
for j,u in [(F('.8'),F('-.518557264074')),(F('.9'),F('-.582281563607')),(F(1),F('-.646159663109'))]:U[j]=min(U[j],u)
assert all(L[j]<=U[j] for j in L)
def poly(j,t):
 # known positive response moment also permits exact e1<=0 and e1+2j e2<=0.
 C=[(F(1),F(0),F(0)),(-F(1),F(0),F(3,2)),(F(0),F(1),F(1,2)),(F(0),-F(1),F(3,2)),(F(1),2*j,F(0))]
 C += [(-F(1),-x,-l) for x,l in L.items()]
 C += [(F(1),j,min(F(0),U[j]+t*F(7,10)))]
 p=set()
 for (a,b,c),(d,e,f) in combinations(C,2):
  D=a*e-b*d
  if not D:continue
  x,y=(c*e-b*f)/D,(a*f-c*d)/D
  if all(a*x+b*y<=c for a,b,c in C):p.add((x,y))
 assert p
 return p
mom={}
for mode in ['Q','stripe']:
 c,old,counts=moments(mode);N,G=build(mode);assert N==64
 mom[mode]={'local_row_sum_poly':list(map(str,c)),'naive_poly':list(map(str,old)),'ordered_triples':counts,'pauli_groups':[[list(k),n]for k,n in sorted(G.items())],'pauli_strings':sum(G.values())}
Mu={}
for j in sorted(L):
 for mode in mom:
  m=mom[mode]
  local=sum(F(a)*j**k for k,a in enumerate(m['local_row_sum_poly']))
  global_l1=cap(64,{tuple(k):n for k,n in m['pauli_groups']},j)
  naive=sum(F(a)*j**k for k,a in enumerate(m['naive_poly']))
  Mu[j,mode]=(min(local,global_l1),local,global_l1,naive)
S_U=F(17,3)
results=[];contr=[]
for j in sorted(L):
 for t in map(F,['.01','.025','.05','.1','.2','.5','1']):
  p=poly(j,t)
  R=[(-F(8,3)*x,-F(4,3)*x-F(8,3)*j*y)for x,y in p]
  for k,m in enumerate(['Q','stripe']):
   fl=min(a[k]for a in R);fu=max(a[k]for a in R)
   assert 0<=fl<=fu
   M,local,G,naive=Mu[j,m]
   s=sqrtlo(fl**3/(4*M));ch=outlo(fl**2/M)
   gl=[outlo(fl**2/(M+fl*(F(44,7)*t*i)**2)) for i in range(1,9)]
   gu=[outhi(fu/(6*t*i)**2) for i in range(1,9)]
   chu=outhi(S_U/t-2*sum(gl))
   assert ch<=chu
   results.append({'J2':str(j),'T':str(t),'mode':m,'E_L':str(L[j]),'U':str(U[j]),'F':[str(outlo(fl)),str(outhi(fu))],'M3_U':str(M),'M3_local':str(local),'M3_global_pauli':str(G),'M3_naive':str(naive),'S':[str(s),str(outhi(S_U))],'chi':[str(ch),str(chu)],'G1_8_L':list(map(str,gl)),'G1_8_U':list(map(str,gu)),'fsum_band_cutoff_sq':str(2*M/fl)if fl else None,'fsum_band_mass_L':str(fl/2),'vertices':len(p)})
  q,r=results[-2:]
  static_diff=[F(q['chi'][0])-F(r['chi'][1]),F(q['chi'][1])-F(r['chi'][0])]
  dl,du=min(a-b for a,b in R),max(a-b for a,b in R)
  winner='Q' if dl>0 else 'stripe' if du<0 else 'unresolved'
  gap=dl if dl>0 else -du if du<0 else F(0)
  if gap:
   M=Mu[j,winner][0];cut=2*M/gap
   # exact comparison at every Matsubara j>=n using pi>3. Strict since nu²>36 T² n².
   n=isqrt((cut/(36*t*t)).numerator//(cut/(36*t*t)).denominator)
   while 36*t*t*n*n<cut:n+=1
   assert n>0
   # cut gives band-weight difference and scaled Matsubara difference >= gap/2
  else:cut=None;n=None
  contr.append({'J2':str(j),'T':str(t),'F_Q_minus_stripe':[str(outlo(dl)),str(outhi(du))],'static_chi_Q_minus_stripe':list(map(str,static_diff)),'winner':winner,'strict_gap':str(gap),'band_cutoff_sq':str(cut)if cut else None,'band_diff_L':str(gap/2),'Matsubara_min_index':n,'nu_squared_times_G_difference_L':str(gap/2)})
json.dump({'geometry':'square64_P spin-half, 128 NN 128 NNN, physical S.S/site','moments':mom,'rows':results,'contrasts':contr},open('rows.json','w'),indent=2)
from collections import Counter
print('mode rows',len(results),'positive F and response',sum(F(x['F'][0])>0 for x in results))
print('contrasts',len(contr),dict(Counter(x['winner'] for x in contr)),'static strict',sum(F(x['static_chi_Q_minus_stripe'][0])>0 or F(x['static_chi_Q_minus_stripe'][1])<0 for x in contr))
print('all mode moment norm improvements vs naive',sum(F(x['M3_U'])<F(x['M3_naive'])for x in results),'Pauli vs local',sum(F(x['M3_global_pauli'])<F(x['M3_local'])for x in results))
for x in contr:
 if x['winner']!='unresolved':print('STRICT',x)
