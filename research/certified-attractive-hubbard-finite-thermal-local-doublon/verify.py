import json,math
from fractions import Fraction as F
from math import isqrt
G=10**32
ground=json.loads("[{\"N\":{\"candidate\":[\"189302506247695343087384351326922200257152141974991915000503/75557863725914323419136000000000000000000000000000000000000\",\"624919404523149182686328880977715640299518847097658689941/120892581961462917470617600000000000000000000000000000000\"],\"display\":[2.505397809212672,5.169212158297318],\"prior\":[\"21923991367110212511/10000000000000000000\",\"51881821982933029923/10000000000000000000\"],\"selected\":[\"189302506247695343087384351326922200257152141974991915000503/75557863725914323419136000000000000000000000000000000000000\",\"624919404523149182686328880977715640299518847097658689941/120892581961462917470617600000000000000000000000000000000\"]},\"P0\":{\"candidate\":[\"0\",\"18968752207540327991841378727926619745894371406032567197/75557863725914323419136000000000000000000000000000000000000\"],\"display\":[0,0.00025104934512639685],\"prior\":[\"0\",\"1123416391255178363/5000000000000000000\"],\"selected\":[\"0\",\"18968752207540327991841378727926619745894371406032567197/75557863725914323419136000000000000000000000000000000000000\"]},\"P1\":{\"candidate\":[\"0\",\"281661313397707969569810938089141410948734366457124871233/9444732965739290427392000000000000000000000000000000000000\"],\"display\":[0,0.029822051551847216],\"prior\":[\"0\",\"907332119682717463/2500000000000000000\"],\"selected\":[\"0\",\"281661313397707969569810938089141410948734366457124871233/9444732965739290427392000000000000000000000000000000000000\"]},\"P2\":{\"candidate\":[\"0\",\"27144623378534283242946717452836837/62500000000000000000000000000000000\"],\"display\":[0,0.43431397405654854],\"prior\":[\"0\",\"8076008632889787489/10000000000000000000\"],\"selected\":[\"0\",\"27144623378534283242946717452836837/62500000000000000000000000000000000\"]},\"P3\":{\"candidate\":[\"0\",\"1\"],\"display\":[0,1],\"prior\":[\"0\",\"1\"],\"selected\":[\"0\",\"1\"]},\"P3-5\":{\"candidate\":[\"64764810882314778684162513190885737785376272940550010697/120892581961462917470617600000000000000000000000000000000\",\"1\"],\"display\":[0.5357219593751413,1],\"prior\":[\"1915624156399064153/10000000000000000000\",\"1\"],\"selected\":[\"64764810882314778684162513190885737785376272940550010697/120892581961462917470617600000000000000000000000000000000\",\"1\"]},\"P4\":{\"candidate\":[\"0\",\"1\"],\"display\":[0,1],\"prior\":[\"0\",\"1\"],\"selected\":[\"0\",\"1\"]},\"P5\":{\"candidate\":[\"0\",\"106854798696617610553174255230923594191346799587348585637/120892581961462917470617600000000000000000000000000000000\"],\"display\":[0,0.8838821784009862],\"prior\":[\"0\",\"1\"],\"selected\":[\"0\",\"106854798696617610553174255230923594191346799587348585637/120892581961462917470617600000000000000000000000000000000\"]},\"P6\":{\"candidate\":[\"0\",\"20456494715834595333240880977715640299518847097658689941/120892581961462917470617600000000000000000000000000000000\"],\"display\":[0,0.16921215829731834],\"prior\":[\"0\",\"1591831377240382103/2500000000000000000\"],\"selected\":[\"0\",\"20456494715834595333240880977715640299518847097658689941/120892581961462917470617600000000000000000000000000000000\"]},\"P_N4_M1\":{\"candidate\":[\"0\",\"1\"],\"display\":[0,1],\"prior\":[\"0\",\"1\"],\"selected\":[\"0\",\"1\"]},\"P_one_species_full\":{\"candidate\":[\"0\",\"1\"],\"display\":[0,1],\"prior\":[\"0\",\"1\"],\"selected\":[\"0\",\"1\"]},\"PabsSz15\":{\"candidate\":[\"0\",\"1\"],\"display\":[0,1],\"prior\":[\"0\",\"1\"],\"selected\":[\"0\",\"1\"]},\"PabsSz_ge1\":{\"candidate\":[\"0\",\"1\"],\"display\":[0,1],\"prior\":[\"0\",\"1\"],\"selected\":[\"0\",\"1\"]},\"Pbothspin\":{\"candidate\":[\"0\",\"1\"],\"display\":[0,1],\"prior\":[\"0\",\"1\"],\"selected\":[\"0\",\"1\"]},\"Pspin_balanced\":{\"candidate\":[\"0\",\"1\"],\"display\":[0,1],\"prior\":[\"0\",\"1\"],\"selected\":[\"0\",\"1\"]},\"Sz2\":{\"candidate\":[\"0\",\"9/4\"],\"display\":[0,2.25],\"prior\":[\"0\",\"9/4\"],\"selected\":[\"0\",\"9/4\"]},\"charge4sq\":{\"candidate\":[\"0\",\"19229151202893030711348062794387856229104997753819469365881/7555786372591432341913600000000000000000000000000000000000\"],\"display\":[0,2.5449569713414153],\"prior\":[\"0\",\"10925622866546104543/2500000000000000000\"],\"selected\":[\"0\",\"19229151202893030711348062794387856229104997753819469365881/7555786372591432341913600000000000000000000000000000000000\"]}},{\"N\":{\"candidate\":[\"93102987989831434838817181502640782799658169011020380245867/37778931862957161709568000000000000000000000000000000000000\",\"129677914070747887336849676307827051/25000000000000000000000000000000000\"],\"display\":[2.46441557235027,5.187116562829916],\"prior\":[\"2194284576844983431/1000000000000000000\",\"51980657773832237253/10000000000000000000\"],\"selected\":[\"93102987989831434838817181502640782799658169011020380245867/37778931862957161709568000000000000000000000000000000000000\",\"129677914070747887336849676307827051/25000000000000000000000000000000000\"]},\"P0\":{\"candidate\":[\"0\",\"44140385295251318555403480332061868710316404224886009769/151115727451828646838272000000000000000000000000000000000000\"],\"display\":[0,0.0002920965675748211],\"prior\":[\"0\",\"1119487481330126971/5000000000000000000\"],\"selected\":[\"0\",\"44140385295251318555403480332061868710316404224886009769/151115727451828646838272000000000000000000000000000000000000\"]},\"P1\":{\"candidate\":[\"0\",\"10201016334931645390826084624658333415668517636497302615083/302231454903657293676544000000000000000000000000000000000000\"],\"display\":[0,0.0337523317623688],\"prior\":[\"0\",\"3618281839126789663/10000000000000000000\"],\"selected\":[\"0\",\"10201016334931645390826084624658333415668517636497302615083/302231454903657293676544000000000000000000000000000000000000\"]},\"P2\":{\"candidate\":[\"0\",\"225991748811687570282509877427037962015520133512053569217/483570327845851669882470400000000000000000000000000000000\"],\"display\":[0,0.4673399830349542],\"prior\":[\"0\",\"805715423155016569/1000000000000000000\"],\"selected\":[\"0\",\"225991748811687570282509877427037962015520133512053569217/483570327845851669882470400000000000000000000000000000000\"]},\"P3\":{\"candidate\":[\"0\",\"1\"],\"display\":[0,1],\"prior\":[\"0\",\"1\"],\"selected\":[\"0\",\"1\"]},\"P3-5\":{\"candidate\":[\"62344012144811902714722334516534053/125000000000000000000000000000000000\",\"1\"],\"display\":[0.4987520971584952,1],\"prior\":[\"1942611758459570443/10000000000000000000\",\"1\"],\"selected\":[\"62344012144811902714722334516534053/125000000000000000000000000000000000\",\"1\"]},\"P4\":{\"candidate\":[\"0\",\"1\"],\"display\":[0,1],\"prior\":[\"0\",\"1\"],\"selected\":[\"0\",\"1\"]},\"P5\":{\"candidate\":[\"0\",\"28871207636537092873082976340205783/31250000000000000000000000000000000\"],\"display\":[0,0.923878644369187],\"prior\":[\"0\",\"1\"],\"selected\":[\"0\",\"28871207636537092873082976340205783/31250000000000000000000000000000000\"]},\"P6\":{\"candidate\":[\"0\",\"4677914070747887336849676307827051/25000000000000000000000000000000000\"],\"display\":[0,0.18711656282991548],\"prior\":[\"0\",\"1596716258335169613/2500000000000000000\"],\"selected\":[\"0\",\"4677914070747887336849676307827051/25000000000000000000000000000000000\"]},\"P_N4_M1\":{\"candidate\":[\"0\",\"1\"],\"display\":[0,1],\"prior\":[\"0\",\"1\"],\"selected\":[\"0\",\"1\"]},\"P_one_species_full\":{\"candidate\":[\"0\",\"1\"],\"display\":[0,1],\"prior\":[\"0\",\"1\"],\"selected\":[\"0\",\"1\"]},\"PabsSz15\":{\"candidate\":[\"0\",\"1\"],\"display\":[0,1],\"prior\":[\"0\",\"1\"],\"selected\":[\"0\",\"1\"]},\"PabsSz_ge1\":{\"candidate\":[\"0\",\"1\"],\"display\":[0,1],\"prior\":[\"0\",\"1\"],\"selected\":[\"0\",\"1\"]},\"Pbothspin\":{\"candidate\":[\"0\",\"1\"],\"display\":[0,1],\"prior\":[\"0\",\"1\"],\"selected\":[\"0\",\"1\"]},\"Pspin_balanced\":{\"candidate\":[\"0\",\"1\"],\"display\":[0,1],\"prior\":[\"0\",\"1\"],\"selected\":[\"0\",\"1\"]},\"Sz2\":{\"candidate\":[\"0\",\"9/4\"],\"display\":[0,2.25],\"prior\":[\"0\",\"9/4\"],\"selected\":[\"0\",\"9/4\"]},\"charge4sq\":{\"candidate\":[\"0\",\"808774554481027127205148514190916673817056238427907785300177/302231454903657293676544000000000000000000000000000000000000\"],\"display\":[0,2.676010525571672],\"prior\":[\"0\",\"42563109543403623/9765625000000000\"],\"selected\":[\"0\",\"808774554481027127205148514190916673817056238427907785300177/302231454903657293676544000000000000000000000000000000000000\"]}}]")
def fl(x):return x.numerator//x.denominator
def ce(x):return -fl(-x)
def expgrid(x):
 x=F(x)
 if x<0:
  a,b=expgrid(-x)
  return G*G//b, -(-G*G//a)
 k=0
 while x>1:x/=2;k+=1
 s=term=F(1)
 for j in range(1,41):term*=x/j;s+=term
 tail=term*x/41/(1-x/42)
 a,b=fl(G*s),ce(G*(s+tail))
 for _ in range(k):a,b=a*a//G,-(-b*b//G)
 return a,b
def sqrtup(x):
 q=ce(x*10**24);return F(isqrt(q)+1,10**12)


from math import comb
from functools import lru_cache
tiles=json.loads("[{\"u\":4,\"p\":3,\"norm\":999999621336,\"num\":-4688724091248,\"E\":\"-195363503802/41666650889\"},{\"u\":4,\"p\":4,\"norm\":1000000768514,\"num\":-5012506999152,\"E\":\"-2506253499576/500000384257\"},{\"u\":8,\"p\":3,\"norm\":1000000032244,\"num\":-2774232397632,\"E\":\"-693558099408/250000008061\"},{\"u\":8,\"p\":4,\"norm\":999998854118,\"num\":-3025919330944,\"E\":\"-1512959665472/499999427059\"}]")
raw=json.loads("[\"Hubbard/square_64_P_25_-4,-122673/50000,-490692/3125,-2.45346,-157.02144,64,HUB-EXT36-HALF,ready; SU(2)/PH exact transfer,HUB-EXT36-HALF — three direct 8×8 half-filled proofs and four attractive-sector transfers,1394,3,01ea921518040d4e97f6c1bdce53496e7ae9d753,https://github.com/jjoshua2/open-problems/blob/9d91b5bec7fd14a2c9dd676386047a35a36bddc9/CERTIFIED_LOWER_BOUNDS.md#L1394\",\"Hubbard/square_64_P_25_-8,-922273/250000,-3689092/15625,-3.689092,-236.101888,64,HUB-FIN-PQG-TRANSFER,ready; improves prior,\\\"HUB-FIN-PQG — 24 additional strictly tighter finite Hubbard floors (ten direct, fourteen derived)\\\",1077,2,01ea921518040d4e97f6c1bdce53496e7ae9d753,https://github.com/jjoshua2/open-problems/blob/9d91b5bec7fd14a2c9dd676386047a35a36bddc9/CERTIFIED_LOWER_BOUNDS.md#L1077\",\"Hubbard/square_64_P_28_-4,-8253/3125,-528192/3125,-2.64096,-169.02144,64,HUB-EXT36-HALF,ready; SU(2)/PH exact transfer,HUB-EXT36-HALF — three direct 8×8 half-filled proofs and four attractive-sector transfers,1396,3,01ea921518040d4e97f6c1bdce53496e7ae9d753,https://github.com/jjoshua2/open-problems/blob/9d91b5bec7fd14a2c9dd676386047a35a36bddc9/CERTIFIED_LOWER_BOUNDS.md#L1396\",\"Hubbard/square_64_P_28_-8,-1016023/250000,-4064092/15625,-4.064092,-260.101888,64,HUB-FIN-PQG-TRANSFER,ready; improves prior,\\\"HUB-FIN-PQG — 24 additional strictly tighter finite Hubbard floors (ten direct, fourteen derived)\\\",1082,2,01ea921518040d4e97f6c1bdce53496e7ae9d753,https://github.com/jjoshua2/open-problems/blob/9d91b5bec7fd14a2c9dd676386047a35a36bddc9/CERTIFIED_LOWER_BOUNDS.md#L1082\",\"Hubbard/square_64_P_32_-4,-36137/12500,-578192/3125,-2.89096,-185.02144,64,HUB-EXT36-HALF,ready; SU(2)/PH exact transfer,HUB-EXT36-HALF — three direct 8×8 half-filled proofs and four attractive-sector transfers,1397,3,01ea921518040d4e97f6c1bdce53496e7ae9d753,https://github.com/jjoshua2/open-problems/blob/9d91b5bec7fd14a2c9dd676386047a35a36bddc9/CERTIFIED_LOWER_BOUNDS.md#L1397\",\"Hubbard/square_64_P_32_-8,-1141023/250000,-4564092/15625,-4.564092,-292.101888,64,HUB-FIN-PQG-TRANSFER,ready; improves prior,\\\"HUB-FIN-PQG — 24 additional strictly tighter finite Hubbard floors (ten direct, fourteen derived)\\\",1087,2,01ea921518040d4e97f6c1bdce53496e7ae9d753,https://github.com/jjoshua2/open-problems/blob/9d91b5bec7fd14a2c9dd676386047a35a36bddc9/CERTIFIED_LOWER_BOUNDS.md#L1087\"]")
Ls={}
for a in raw:
 s=a.split(",");p,u=map(int,s[0].split("_")[-2:]);Ls[p,-u]=F(s[1])
def logpair(x):
 assert x>0
 if x<1:
  a,b=logpair(1/x);return -b,-a
 k=0
 while x>2:x/=2;k+=1
 def a(x):
  z=(x-1)/(x+1);s=2*sum(z**(2*j+1)/(2*j+1)for j in range(30));return s,s+2*z**61/(61*(1-z*z))
 l,u=a(x);L,U=a(F(2));return l+k*L,u+k*U
def eb(x):
 a,b=expgrid(x);return F(a,G),F(b,G)
rlo=F(14142135623730950488,10**19);rhi=rlo+F(1,10**19);assert rlo*rlo<2<rhi*rhi
# exact rank lower and positive heat upper from cosine bounds.
cos=[(F(1),F(1)),(rlo/2,rhi/2),(F(0),F(0)),(-rhi/2,-rlo/2),(F(-1),F(-1)),(-rhi/2,-rlo/2),(F(0),F(0)),(rlo/2,rhi/2)]
eps=sorted(-2*(a[1]+b[1])for a in cos for b in cos)
def C(p):return -sum(eps[:p])
def dephase(p,u,T):
 # finite bath M=63, add p-1→p, q depends other local bit.
 M=63;rho=F(p,64);r=F(p,M-p+1)
 xlo={};xhi={}
 for q in [p-1,p]:
  low=-(C(p)+u*min(p,q))/(p*T)
  high=(C(p-1)-u*max(0,q-(p-1)))/((M-p+1)*T)
  xlo[q]=r*eb(low)[0];xhi[q]=r*eb(high)[1]
 l,h=xlo[p],xhi[p]
 yl=xlo[p-1]*eb(u/T)[0];yh=xhi[p-1]*eb(u/T)[1]
 fac=1/((eb(2/T)[1]+eb(-2/T)[1])/2)**2
 p0=fac/(1+2*h+h*yh);p1=fac*2*l/(1+2*l+l*yh);p2=fac*l*yl/(1+2*l+l*yl)
 if p==32:p0=p2=fac/(2+2*h);p1=fac*l/(1+l)
 assert 0<=p0+p1+p2<=1
 return max(rho*rho,p2,p0-1+2*rho),min(rho,rho-p1/2)
@lru_cache(None)
def atom(p,u,T):
 # log canonical atom partition using shifted maximum exponent, exact integer overlap multiplicity.
 ds=range(max(0,2*p-64),p+1);m=max(u*d for d in ds)
 zL=zU=F(0)
 for d in ds:
  count=comb(64,p)*comb(p,d)*comb(64-p,p-d)
  a,b=eb((u*d-m)/T)
  zL+=count*a;zU+=count*b
 assert zL>0
 return logpair(zL)[0]+m/T,logpair(zU)[1]+m/T
@lru_cache(None)
def heat(T):
 a=sum(eb(-e/T)[1]for e in eps)/64
 return logpair(a)[1]
def secants(p,u,T):
 r=F(p,64);l,h=r*r,r;fhi=-T*atom(p,u,T)[0]/64
 for delta in map(F,['.5','1','2','3','4','6','8','12','16','24','32','48']):
  low=-T*(atom(p,u-delta,T)[1]+2*p*heat(T))/64
  high=-T*(atom(p,u+delta,T)[1]+2*p*heat(T))/64
  l=max(l,(low-fhi)/delta);h=min(h,(fhi-high)/delta)
 assert l<=h
 return l,h
out=[]
for u in (4,8):
 E={x['p']:F(x['E']) for x in tiles if x['u']==u}
 for p in (25,28,32):
  rho=F(p,64);EU=((32-p)*E[3]+(p-24)*E[4]-u*p)/64;K0=-2*C(p)/64
  S=2*logpair(F(comb(64,p)))[1]/64
  lowT=[]
  for T in map(F,['0','.01','.05','.1','.2','.5','1','2','4','8','16','32']):
   Ehi=EU+T*S
   baseL=max(rho*rho,(K0-Ehi)/u);baseU=rho
   if u==8:baseL=max(baseL,(Ls[p,4]-Ehi)/4)
   if u==4:baseU=min(baseU,(Ehi-Ls[p,8])/4)
   lo,hi=dephase(p,F(u),T) if T>=F(1,2) else (rho*rho,rho)
   al,ah=secants(p,F(u),T) if T>=F(1,2) else (rho*rho,rho)
   l=max(baseL,lo,al);h=min(baseU,hi,ah)
   assert l<=h
   def rnd(a,b):return [str(F(fl(a*10**12),10**12)),str(F(ce(b*10**12),10**12))]
   out.append(dict(p=p,u=u,T=str(T),Utrial=str(EU),K0=str(K0),base=rnd(baseL,baseU),dephase=rnd(lo,hi),atom=rnd(al,ah),selected=rnd(l,h)))
for u in (4,8):
 for p in (25,28,32):
  rr=[r for r in out if r['u']==u and r['p']==p]
  for hot in rr:
   if F(hot['T'])>=8:print('hot',u,p,hot['T'],hot['selected'],'ground',rr[0]['selected'],'gap',float(F(rr[0]['selected'][0])-F(hot['selected'][1])))
contrasts=[]
for r in out:
 for s in out:
  if (r['u'],r['p'])!=(s['u'],s['p']) or F(r['T'])>=F(s['T']):continue
  a,b=map(F,r['selected']);c,d=map(F,s['selected']);q='decrease' if a>d else 'increase' if c>b else 'overlap'
  contrasts.append([r['u'],r['p'],r['T'],s['T'],q,str(a-d if q=='decrease' else c-b if q=='increase' else F(0))])
print('SUMMARY',len(out),len(contrasts),{k:sum(r[4]==k for r in contrasts)for k in ['decrease','increase','overlap']})
print('ROWS '+json.dumps(out,separators=(',',':')))
print('CONTRASTS '+json.dumps(contrasts,separators=(',',':')))

# Independent literal negative-U insertion/removal sign identities on two-site 16-mode-state Fock space.
def mm(A,B):return [[sum(x*y for x,y in zip(a,b))for b in zip(*B)]for a in A]
def add(A,B):return [[x+y for x,y in zip(a,b)]for a,b in zip(A,B)]
def sub(A,B):return [[x-y for x,y in zip(a,b)]for a,b in zip(A,B)]
def trans(A):return list(map(list,zip(*A)))
def zeros():return [[0]*16 for _ in range(16)]
def op(i,create):
 C=zeros()
 for s in range(16):
  if bool(s>>i&1)!=create:C[s^(1<<i)][s]=(-1)**((s&((1<<i)-1)).bit_count())
 return C
for U in [-4,-8]:
 K=[zeros(),zeros()];H=zeros()
 for sp in range(2):
  for i,j in [(sp,sp+2),(sp+2,sp)]:K[sp]=sub(K[sp],mm(op(i,True),op(j,False)))
  H=add(H,K[sp])
 for s in range(16):H[s][s]+=U*sum((s>>i&3)==3 for i in (0,2))
 for sp in range(2):
  for create in [False,True]:
   A=zeros()
   for i in [sp,sp+2]:
    C=op(i,create);A=add(A,mm(trans(C),sub(mm(H,C),mm(C,H))))
   want=[[-v for v in r]for r in K[sp]]
   for s in range(16):
    p=sum(s>>i&1 for i in [sp,sp+2]);q=sum(s>>(i^1)&1 for i in [sp,sp+2])
    D=sum((s>>i&1)*(s>>(i^1)&1) for i in [sp,sp+2])
    assert max(0,p+q-2)<=D<=min(p,q)
    if create:want[s][s]+=U*(q-D);assert U*(q-D)<=U*max(0,q-p)
    else:want[s][s]-=U*D;assert -U*D<=-U*min(p,q)
   assert A==want
for tile in tiles:assert F(tile["num"],tile["norm"])==F(tile["E"])
print("literal negative-U CAR insertion/removal 8 matrices and all diagonal signs PASS; prior 4 tile E=num/norm exact")
