from fractions import Fraction as F
from itertools import product,combinations,permutations
from collections import Counter
from functools import lru_cache
from math import factorial
import json
R=json.loads("{\"geometry\":[{\"L\":4,\"N\":256,\"bonds\":768,\"counts\":{\"0\":74,\"2\":91,\"3\":91},\"good_fraction\":\"91/128\"},{\"L\":6,\"N\":864,\"bonds\":2592,\"counts\":{\"0\":182,\"2\":341,\"3\":341},\"good_fraction\":\"341/432\"},{\"L\":8,\"N\":2048,\"bonds\":6144,\"counts\":{\"0\":338,\"2\":855,\"3\":855},\"good_fraction\":\"855/1024\"}],\"random_rank_counts\":{\"0\":2520,\"1\":7560,\"2\":12600,\"3\":17640},\"rows\":[{\"spin\":\"1/2\",\"depth\":4,\"U\":\"-4886423/10000000\",\"alpha\":\"-103/250\",\"previous\":\"71/500\",\"old_recomputed_T\":\"71473/500000\",\"common_lambda_free_intercept_T\":\"145329/1000000\",\"separate_rank_T\":\"1463/10000\",\"random_dual_nonwin_T\":\"34793/250000\",\"line\":[\"1883547357763453970345885884267/2000000000000000000000000000000\",\"15849/15625\"],\"rank_refs\":[{\"a\":\"830436749684866258369332708267/1000000000000000000000000000000\",\"root\":\"823/1000\",\"leaf\":\"45763/250000\",\"intercept\":\"693147749684866258369332708267/1000000000000000000000000000000\",\"local_jlogs\":{\"0\":\"693147180559945309417232121459/1000000000000000000000000000000\",\"1\":\"876199749684866258369332708267/1000000000000000000000000000000\"}},{\"a\":\"131638826009823463997069147/125000000000000000000000000\",\"root\":\"1121/1000\",\"leaf\":\"74497/250000\",\"intercept\":\"89734263509823463997069147/125000000000000000000000000\",\"local_jlogs\":{\"1/2\":\"414809397114021258728183984629/500000000000000000000000000000\",\"3/2\":\"159575201009823463997069147/125000000000000000000000000\"}}],\"local_resultant_sectors\":4,\"margin\":\"10435624066841383968951317379/20000000000000000000000000000000000\",\"finite_seam\":[{\"L\":4,\"line\":[\"222695700917910264198350792456263/256000000000000000000000000000000\",\"1442259/2000000\"],\"conditional_T_if_same_U\":\"66901/500000\"},{\"L\":6,\"line\":[\"153688487171849570040376666528117/172800000000000000000000000000000\",\"200167/250000\"],\"conditional_T_if_same_U\":\"136977/1000000\"},{\"L\":8,\"line\":[\"1844716737917014659228756888101427/2048000000000000000000000000000000\",\"2710179/3200000\"],\"conditional_T_if_same_U\":\"138893/1000000\"}],\"sufficient_L_if_upper_error_lt_half_margin\":142392},{\"spin\":\"1/2\",\"depth\":6,\"U\":\"-4886423/10000000\",\"alpha\":\"-109/250\",\"previous\":\"51/500\",\"old_recomputed_T\":\"51181/500000\",\"common_lambda_free_intercept_T\":\"10469/100000\",\"separate_rank_T\":\"10567/100000\",\"random_dual_nonwin_T\":\"49743/500000\",\"line\":[\"989886278463288426932082046649/1000000000000000000000000000000\",\"3383327/3000000\"],\"rank_refs\":[{\"a\":\"852385680559945309417232121459/1000000000000000000000000000000\",\"root\":\"443/500\",\"leaf\":\"106159/500000\",\"intercept\":\"693147180559945309417232121459/1000000000000000000000000000000\",\"local_jlogs\":{\"0\":\"693147180559945309417232121459/1000000000000000000000000000000\",\"1\":\"905465146622446784719927840171/1000000000000000000000000000000\"}},{\"a\":\"1127386876366631544446931971839/1000000000000000000000000000000\",\"root\":\"31/25\",\"leaf\":\"5533/15625\",\"intercept\":\"729010876366631544446931971839/1000000000000000000000000000000\",\"local_jlogs\":{\"1/2\":\"861802876366631544446931971839/1000000000000000000000000000000\",\"3/2\":\"696485359146480093551143647367/500000000000000000000000000000\"}}],\"local_resultant_sectors\":4,\"margin\":\"9840759293577826067039180051/300000000000000000000000000000000000\",\"finite_seam\":[{\"L\":4,\"line\":[\"57863048510438611649628527369521/64000000000000000000000000000000\",\"307882757/384000000\"],\"conditional_T_if_same_U\":\"9493/100000\"},{\"L\":6,\"line\":[\"200313807193468188370404050480039/216000000000000000000000000000000\",\"1153714507/1296000000\"],\"conditional_T_if_same_U\":\"97621/1000000\"},{\"L\":8,\"line\":[\"481747320800371181159221189205733/512000000000000000000000000000000\",\"192849639/204800000\"],\"conditional_T_if_same_U\":\"49629/500000\"}],\"sufficient_L_if_upper_error_lt_half_margin\":1884239},{\"spin\":\"1/2\",\"depth\":8,\"U\":\"-4886423/10000000\",\"alpha\":\"-473/1000\",\"previous\":\"41/1250\",\"old_recomputed_T\":\"16409/500000\",\"common_lambda_free_intercept_T\":\"1063/31250\",\"separate_rank_T\":\"34537/1000000\",\"random_dual_nonwin_T\":\"15923/500000\",\"line\":[\"3371128469035057268428044673/3125000000000000000000000000\",\"3969439/3000000\"],\"rank_refs\":[{\"a\":\"891913680559945309417232121459/1000000000000000000000000000000\",\"root\":\"99/100\",\"leaf\":\"132511/500000\",\"intercept\":\"693147180559945309417232121459/1000000000000000000000000000000\",\"local_jlogs\":{\"0\":\"693147180559945309417232121459/1000000000000000000000000000000\",\"1\":\"479084249164077536510192319337/500000000000000000000000000000\"}},{\"a\":\"1265608539622491342376716469261/1000000000000000000000000000000\",\"root\":\"361/250\",\"leaf\":\"7093/15625\",\"intercept\":\"754912539622491342376716469261/1000000000000000000000000000000\",\"local_jlogs\":{\"1/2\":\"115643024243586512874493432551/125000000000000000000000000000\",\"3/2\":\"1606072539622491342376716469261/1000000000000000000000000000000\"}}],\"local_resultant_sectors\":4,\"margin\":\"444049305556360901863385797/9375000000000000000000000000000000\",\"finite_seam\":[{\"L\":4,\"line\":[\"123813706699018844105062249371743/128000000000000000000000000000000\",\"361218949/384000000\"],\"conditional_T_if_same_U\":\"5989/200000\"},{\"L\":6,\"line\":[\"430933931972060472287836357770529/432000000000000000000000000000000\",\"1353578699/1296000000\"],\"conditional_T_if_same_U\":\"15533/500000\"},{\"L\":8,\"line\":[\"1039482622642622425933425251059371/1024000000000000000000000000000000\",\"226258023/204800000\"],\"conditional_T_if_same_U\":\"31757/1000000\"}],\"sufficient_L_if_upper_error_lt_half_margin\":525510},{\"spin\":\"1\",\"depth\":3,\"U\":\"-1462948907/1000000000\",\"alpha\":\"-123/100\",\"previous\":\"53/200\",\"old_recomputed_T\":\"133169/500000\",\"common_lambda_free_intercept_T\":\"269851/1000000\",\"separate_rank_T\":\"5441/20000\",\"random_dual_nonwin_T\":\"5207/20000\",\"line\":[\"3013282555035291644143906022287/2000000000000000000000000000000\",\"1586269/3000000\"],\"rank_refs\":[{\"a\":\"1302481563413661145200206268453/1000000000000000000000000000000\",\"root\":\"391/1000\",\"leaf\":\"24549/250000\",\"intercept\":\"1106089563413661145200206268453/1000000000000000000000000000000\",\"local_jlogs\":{\"0\":\"274653072167027422848811309231/250000000000000000000000000000\",\"1\":\"301071086355984548762148123283/250000000000000000000000000000\",\"2\":\"1400677563413661145200206268453/1000000000000000000000000000000\"}},{\"a\":\"855400495810815249471849876917/500000000000000000000000000000\",\"root\":\"57/100\",\"leaf\":\"97057/500000\",\"intercept\":\"564229495810815249471849876917/500000000000000000000000000000\",\"local_jlogs\":{\"0\":\"274653072167027422848811309231/250000000000000000000000000000\",\"1\":\"661286495810815249471849876917/500000000000000000000000000000\",\"2\":\"1710800750354921480173722137107/1000000000000000000000000000000\",\"3\":\"2195462128965237294500582374343/1000000000000000000000000000000\"}}],\"local_resultant_sectors\":7,\"margin\":\"15393832978164213007332736433/40000000000000000000000000000000000\",\"finite_seam\":[{\"L\":4,\"line\":[\"355506021869651656780343595560493/256000000000000000000000000000000\",\"144350479/384000000\"],\"conditional_T_if_same_U\":\"251477/1000000\"},{\"L\":6,\"line\":[\"245495357560926082897401317344007/172800000000000000000000000000000\",\"540917729/1296000000\"],\"conditional_T_if_same_U\":\"32093/125000\"},{\"L\":8,\"line\":[\"2947687538124995431434632539135697/2048000000000000000000000000000000\",\"90417333/204800000\"],\"conditional_T_if_same_U\":\"25991/100000\"}],\"sufficient_L_if_upper_error_lt_half_margin\":513938},{\"spin\":\"1\",\"depth\":4,\"U\":\"-1462948907/1000000000\",\"alpha\":\"-1247/1000\",\"previous\":\"31/125\",\"old_recomputed_T\":\"124693/500000\",\"common_lambda_free_intercept_T\":\"5053/20000\",\"separate_rank_T\":\"50983/200000\",\"random_dual_nonwin_T\":\"121719/500000\",\"line\":[\"3055024139591544117702006089289/2000000000000000000000000000000\",\"818411/1500000\"],\"rank_refs\":[{\"a\":\"262130127354491726566460582431/200000000000000000000000000000\",\"root\":\"399/1000\",\"leaf\":\"3187/31250\",\"intercept\":\"221336527354491726566460582431/200000000000000000000000000000\",\"local_jlogs\":{\"0\":\"274653072167027422848811309231/250000000000000000000000000000\",\"1\":\"241733327354491726566460582431/200000000000000000000000000000\",\"2\":\"11036199463165948279362252863/7812500000000000000000000000\"}},{\"a\":\"872186751409542742434851588567/500000000000000000000000000000\",\"root\":\"587/1000\",\"leaf\":\"10211/50000\",\"intercept\":\"565856751409542742434851588567/500000000000000000000000000000\",\"local_jlogs\":{\"0\":\"274653072167027422848811309231/250000000000000000000000000000\",\"1\":\"1335932555321602421223603226951/1000000000000000000000000000000\",\"2\":\"872186751409542742434851588567/500000000000000000000000000000\",\"3\":\"28133635033209724495571141531/12500000000000000000000000000\"}}],\"local_resultant_sectors\":7,\"margin\":\"340762456918741595870649336739/1200000000000000000000000000000000000\",\"finite_seam\":[{\"L\":4,\"line\":[\"14372180242570825274965228066307/10240000000000000000000000000000\",\"74475401/192000000\"],\"conditional_T_if_same_U\":\"23477/100000\"},{\"L\":6,\"line\":[\"1241710668138312507970318709567717/864000000000000000000000000000000\",\"279078151/648000000\"],\"conditional_T_if_same_U\":\"239913/1000000\"},{\"L\":8,\"line\":[\"2983376592920591296326808096422407/2048000000000000000000000000000000\",\"46649427/102400000\"],\"conditional_T_if_same_U\":\"243009/1000000\"}],\"sufficient_L_if_upper_error_lt_half_margin\":677231},{\"spin\":\"1\",\"depth\":6,\"U\":\"-1462948907/1000000000\",\"alpha\":\"-261/200\",\"previous\":\"47/250\",\"old_recomputed_T\":\"18889/100000\",\"common_lambda_free_intercept_T\":\"191721/1000000\",\"separate_rank_T\":\"194101/1000000\",\"random_dual_nonwin_T\":\"45969/250000\",\"line\":[\"3212168489707171350919674160947/2000000000000000000000000000000\",\"455369/750000\"],\"rank_refs\":[{\"a\":\"267633810706209516526798982257/200000000000000000000000000000\",\"root\":\"17/40\",\"leaf\":\"5733/50000\",\"intercept\":\"221769810706209516526798982257/200000000000000000000000000000\",\"local_jlogs\":{\"0\":\"274653072167027422848811309231/250000000000000000000000000000\",\"1\":\"1223507458128795073339728025651/1000000000000000000000000000000\",\"2\":\"290565810706209516526798982257/200000000000000000000000000000\"}},{\"a\":\"936999718088061884142839624831/500000000000000000000000000000\",\"root\":\"13/20\",\"leaf\":\"60691/250000\",\"intercept\":\"572853718088061884142839624831/500000000000000000000000000000\",\"local_jlogs\":{\"0\":\"274653072167027422848811309231/250000000000000000000000000000\",\"1\":\"694235496870478174681071461947/500000000000000000000000000000\",\"2\":\"936999718088061884142839624831/500000000000000000000000000000\",\"3\":\"1230452977383390780350084582781/500000000000000000000000000000\"}}],\"local_resultant_sectors\":7,\"margin\":\"1470355468333615140325686026353/2000000000000000000000000000000000000\",\"finite_seam\":[{\"L\":4,\"line\":[\"373604641924792710096938496178553/256000000000000000000000000000000\",\"41438579/96000000\"],\"conditional_T_if_same_U\":\"35253/200000\"},{\"L\":6,\"line\":[\"259059378305548278899508704400619/172800000000000000000000000000000\",\"155280829/324000000\"],\"conditional_T_if_same_U\":\"180771/1000000\"},{\"L\":8,\"line\":[\"3117735012269452580727914297689997/2048000000000000000000000000000000\",\"25956033/51200000\"],\"conditional_T_if_same_U\":\"367/2000\"}],\"sufficient_L_if_upper_error_lt_half_margin\":225634}]}")
D=[(0,0,0),(1,0,0),(0,1,0),(0,0,1)]
def det3(A):return A[0][0]*(A[1][1]*A[2][2]-A[1][2]*A[2][1])-A[0][1]*(A[1][0]*A[2][2]-A[1][2]*A[2][0])+A[0][2]*(A[1][0]*A[2][1]-A[1][1]*A[2][0])
def geom(L):
 cells=list(product(range(L),repeat=3))
 def w(a):return tuple(x%L for x in a)
 def ep(a,i):return ((0,a),(1,w(tuple(x+y for x,y in zip(a,D[i])))))
 V=[ep(a,i)for a in cells for i in range(4)];S=set(V);n=len(V)
 by={v:[]for s in (0,1)for a in cells for v in [(s,a)]}
 for e in S:
  for v in e:by[v].append(e)
 assert all(len(v)==4 for v in by.values())
 E={frozenset((e,f))for v in by.values()for e,f in combinations(v,2)};assert len(E)==3*n
 # Independent physical line graph by pair endpoint intersection.
 assert E=={frozenset((e,f))for e,f in combinations(V,2)if set(e)&set(f)}
 # Author midpoint order, compute tuple independently from *unwrapped A-side* plus direction.
 f=lambda a:a[0]+2*a[1]+4*a[2]
 def key(e):
  a=e[0][1];i=D.index(w(tuple(x-y for x,y in zip(e[1][1],a))))
  return (2*f(a)+f(D[i]),(a,i))
 order={e:i for i,e in enumerate(sorted(V,key=key))};counts=Counter()
 for e in S:
  a,b=e;i=D.index(w(tuple(x-y for x,y in zip(b[1],a[1]))))
  A=[x for x in by[a]if order[x]<order[e]];B=[x for x in by[b]if order[x]<order[e]]
  assert len(A)==i
  if min(b[1])>0:assert len(B)==3-i
  Lf=A if len(A)>=2 else B if min(b[1])>0 else []
  assert len(Lf)in (0,2,3);counts[len(Lf)]+=1
  assert all(order[x]<order[e]and frozenset((x,e))in E for x in Lf)
  assert all(frozenset((x,y))in E for x,y in combinations(Lf,2))
 assert counts[2]==counts[3]==L**3+(L-1)**3
 # Graph automorphism constructed on diamond A/B vertices, induced edge-site permutation.
 maps=[]
 for p in permutations(range(4)):
  C=[tuple(D[p[j]][k]-D[p[0]][k]for k in range(3))for j in (1,2,3)];assert abs(det3(C))==1
  def lin(a):return tuple(sum(a[j]*C[j][k]for j in range(3))for k in range(3))
  for inv in (False,True):
   def mv(v):
    s,a=v;z=lin(a)
    if s:z=tuple(x+y for x,y in zip(z,D[p[0]]))
    if inv:s=1-s;z=tuple(-x for x in z)
    return s,w(z)
   def me(e):return tuple(sorted(map(mv,e)))
   g={e:me(e)for e in V};assert set(g.values())==S
   assert {frozenset(g[x]for x in h)for h in E}==E;maps.append(g)
 assert len({tuple(g[e]for e in V)for g in maps})==48
 for d in D[1:]:
  g={e:tuple((s,w(tuple(x+y for x,y in zip(a,d))))for s,a in e)for e in S}
  assert set(g.values())==S and {frozenset(g[x]for x in h)for h in E}==E;maps.append(g)
 seen={next(iter(E))};queue=list(seen)
 for h in queue:
  for g in maps:
   e=frozenset(g[x]for x in h)
   if e not in seen:seen.add(e);queue.append(e)
 assert seen==E
 return dict(L=L,N=n,bonds=len(E),counts={str(k):v for k,v in sorted(counts.items())},good_fraction=str(F(counts[2]+counts[3],n)))
for L,g in zip((4,6,8),R['geometry']):assert geom(L)==g
# Exact random global order by sum of dual tetra label priorities, ties away from local clique irrelevant.
# The 8 distinct vertices partition into two independent sets of4 (one endpoint and its 3 opposite-root neighbors).
# Independent combinatorial count via relative-rank product, checked exact permutations with literal edge sums.
rc=Counter()
for p in permutations(range(8)):
 a,b,*z=p;root=a+b
 ra=sum(a+x<root for x in z[:3]);rb=sum(b+x<root for x in z[3:]);rc[max(ra,rb)]+=1
assert {str(k):v for k,v in rc.items()}==R['random_rank_counts']
assert [F(rc[k],40320)for k in range(4)]==[F(1,16),F(3,16),F(5,16),F(7,16)]
# Independent allowed leaf total J via weight multiplicities, not author iterative coupling.
def sectors(S,r):
 ms=[-S+i for i in range(int(2*S)+1)]
 w=Counter(sum(a,F())for a in product(ms,repeat=r));J={m:v-w.get(m+1,0)for m,v in w.items()if m>=0 and v>w.get(m+1,0)}
 assert sum((2*j+1)*n for j,n in J.items())==(2*S+1)**r
 return sorted(J)
# Exact root+leaf H on unnormalized spin ladder basis, 2H = 2SzTz + S+T-+S-T+.
# Ladder matrix similar to normalized Hermitian; spectral values via exact annihilating polynomial and Lagrange traces.
@lru_cache(None)
def local(S,j):
 ms=[-S+i for i in range(int(2*S)+1)];mt=[-j+i for i in range(int(2*j)+1)];B=list(product(ms,mt));I={x:i for i,x in enumerate(B)};n=len(B)
 A=[{}for x in B]
 for i,(a,b)in enumerate(B):
  A[i][i]=2*a*b
  if a<S and b>-j:A[i][I[a+1,b-1]]=(S-a)*(j+b)
  if a>-S and b<j:A[i][I[a-1,b+1]]=(S+a)*(j-b)
 vals=[J*(J+1)-S*(S+1)-j*(j+1)for J in [abs(S-j)+x for x in range(int(2*min(S,j))+1)]]
 def mul(v,e):
  w=[-e*x for x in v]
  for i,row in enumerate(A):
   for k,z in row.items():w[k]+=z*v[i]
  return w
 tr=Counter()
 for i in range(n):
  u=[F(int(k==i))for k in range(n)];v=u
  for e in vals:v=mul(v,e)
  assert not any(v)
  for e in vals:
   v=u;z=F(1)
   for g in vals:
    if g!=e:v=mul(v,g);z*=e-g
   tr[e]+=v[i]/z
 assert sum(tr.values())==n and all(x.denominator==1 for x in tr.values())
 return sorted((e/2,int(m))for e,m in tr.items())
M=10**45
def dn(x):return F((x*M).__floor__(),M)
def up(x):return F((x*M).__ceil__(),M)
def exp(x):
 if x<0:
  a,b=exp(-x);return dn(1/b),up(1/a)
 assert 0<=x<=12
 y=z=F(1)
 for i in range(1,121):y*=x/i;z+=y
 return dn(z),up(z+y*x/121/(1-x/122))
def lunit(x):
 assert 1<=x<=2;z=(x-1)/(x+1);p=z;s=F()
 for j in range(96):s+=p/(2*j+1);p*=z*z
 return dn(2*s),up(2*(s+p/(193*(1-z*z))))
L2=lunit(F(2))
def log(x):
 k=0
 while x>2:x/=2;k+=1
 a,b=lunit(x);return a+k*L2[0],b+k*L2[1]
def refer(S,r,b,kappa):
 jlogs={}
 for j in sectors(S,r):
  z=local(S,j);lo=hi=F()
  for e,m in z:
   a,c=exp(-b*e);lo+=m*a;hi+=m*c
  jlogs[j]=log(lo/(2*j+1))[0],log(hi/(2*j+1))[1]
 a=max(v[0]-kappa*j*(j+1)for j,v in jlogs.items());h=max(v[1]-kappa*j*(j+1)for j,v in jlogs.items())
 return (a+r*S*(S+1)*kappa,h+r*S*(S+1)*kappa,(r*b+r*(r-1)*kappa)/3),jlogs
spec=[
("1/2",".875,.108196",".975,.128545;.975,.116297",".823,.091526;1.121,.148994",".64"),
("1/2",".941,.126016","1.065,.153143;1.065,.136192",".886,.106159;1.24,.177056",".674"),
("1/2","1.049,.158290","1.219,.199505;1.219,.172031",".99,.132511;1.444,.226976",".725"),
("1",".485,.081294",".479,.071329;.479,.071329",".391,.049098;.570,.097057",".295"),
("1",".485,.081294",".490,.074306;.490,.074306",".399,.050992;.587,.102110",".299"),
("1",".485,.081294",".532,.086024;.532,.086024",".425,.057330;.650,.121382",".313")]
def mixture(rows,ps):
 return tuple(sum(p*r[i]for r,p in zip(rows,ps))for i in range(3))
def params(s):return tuple(map(F,s.split(",")))
def chk(U,alpha,T,l):
 lo,hi,c=l;g=alpha-U
 assert c*T<1 and g-T*(hi+c*alpha)>0
 assert g-(T+F(1,10**6))*(lo+c*alpha)<0
 return dn(g-T*(hi+c*alpha))
out=[]
for row,(S0,old,com,sep,b1)in zip(R['rows'],spec):
 S=F(S0);assert S==F(row['spin']);U=F(row['U']);alpha=F(row['alpha']);lD,hD=log(2*S+1)
 olds=[];commons=[];seps=[]
 for i,r in enumerate((2,3)):
  b,k=params(old);l,j=refer(S,r,b,k);assert l[1]-r*S*(S+1)*k<=hD
  olds.append((lD+r*S*(S+1)*k,hD+r*S*(S+1)*k,l[2]))
  b,k=params(com.split(";")[i]);commons.append(refer(S,r,b,k)[0])
  b,k=params(sep.split(";")[i]);l,j=refer(S,r,b,k);seps.append(l)
  rr=row['rank_refs'][i]
  assert F(rr['root'])==b and F(rr['leaf'])==2*k and l[1]<=F(rr['a'])
  assert all(v[1]<=F(rr['local_jlogs'][str(jj)])for jj,v in j.items())
 prior=mixture(olds,[F(1,2)]*2);common=mixture(commons,[F(1,2)]*2);selected=mixture(seps,[F(1,2)]*2)
 r1=refer(S,1,F(b1),F(0))[0];random=mixture([(lD,hD,F(0)),r1,*seps],[F(1,16),F(3,16),F(5,16),F(7,16)])
 for key,l in [('old_recomputed_T',prior),('common_lambda_free_intercept_T',common),('separate_rank_T',selected),('random_dual_nonwin_T',random)]:
  chk(U,alpha,F(row[key]),l)
 T=F(row['separate_rank_T']);margin=chk(U,alpha,T,selected)
 a,c=map(F,row['line']);assert selected[1]<=a and selected[2]==c
 # Revalidate all finite seam comparisons using tighter directed conditional line.
 for gg,ff in zip(R['geometry'],row['finite_seam']):
  f=F(gg['good_fraction']);l=mixture([selected,(lD,hD,F(0))],[f,1-f])
  chk(U,alpha,F(ff['conditional_T_if_same_U']),l)
  assert ff['L']==gg['L']
 assert F(row['margin'])<=margin
 L=row['sufficient_L_if_upper_error_lt_half_margin']
 assert F(3,2*L)*T*(hD-(selected[0]+c*alpha))<margin/2
 out.append(dict(spin=S0,depth=row['depth'],T=str(T),lower_margin=str(margin),sufficientL=L))
print('independent physical diamond edge graph/48 orientations and random dual global sum order PASS; exact spin-coupling matrices and leaf sectors PASS')
print(json.dumps(out,separators=(',',':')))
print('all6 limiting class thresholds, all ablations and finite-seam conditional controls independently PASS')
