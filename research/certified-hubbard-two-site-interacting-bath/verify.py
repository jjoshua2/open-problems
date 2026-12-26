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


from itertools import combinations,product
prior=json.loads("[{\"n\":\"3/10\",\"U\":\"4\",\"T\":\"1\",\"prior\":[\"0\",\"9/400\"],\"coarse\":[\"13431/1000000000000\",\"9/400\"],\"band\":[\"75927/1000000000000\",\"9/400\"],\"selected\":[\"75927/1000000000000\",\"9/400\"],\"strict\":[true,false],\"material\":[false,false]},{\"n\":\"3/10\",\"U\":\"4\",\"T\":\"2\",\"prior\":[\"0\",\"9/400\"],\"coarse\":[\"3867359/125000000000\",\"9/400\"],\"band\":[\"72087381/1000000000000\",\"9/400\"],\"selected\":[\"72087381/1000000000000\",\"9/400\"],\"strict\":[true,false],\"material\":[false,false]},{\"n\":\"3/10\",\"U\":\"4\",\"T\":\"4\",\"prior\":[\"0\",\"9/400\"],\"coarse\":[\"107775153/100000000000\",\"9/400\"],\"band\":[\"1619134067/1000000000000\",\"9/400\"],\"selected\":[\"1619134067/1000000000000\",\"9/400\"],\"strict\":[true,false],\"material\":[true,false]},{\"n\":\"3/10\",\"U\":\"4\",\"T\":\"8\",\"prior\":[\"91/125000\",\"9/400\"],\"coarse\":[\"5349528091/1000000000000\",\"9/400\"],\"band\":[\"6509935847/1000000000000\",\"9/400\"],\"selected\":[\"6509935847/1000000000000\",\"9/400\"],\"strict\":[true,false],\"material\":[true,false]},{\"n\":\"3/5\",\"U\":\"8\",\"T\":\"1\",\"prior\":[\"0\",\"66421/1000000\"],\"coarse\":[\"1437/1000000000000\",\"9/100\"],\"band\":[\"33517/1000000000000\",\"9/100\"],\"selected\":[\"33517/1000000000000\",\"66421/1000000\"],\"strict\":[true,false],\"material\":[false,false]},{\"n\":\"3/5\",\"U\":\"8\",\"T\":\"2\",\"prior\":[\"0\",\"7591/125000\"],\"coarse\":[\"23185929/1000000000000\",\"9/100\"],\"band\":[\"102239497/1000000000000\",\"9/100\"],\"selected\":[\"102239497/1000000000000\",\"7591/125000\"],\"strict\":[true,false],\"material\":[false,false]},{\"n\":\"3/5\",\"U\":\"8\",\"T\":\"4\",\"prior\":[\"0\",\"1671/25000\"],\"coarse\":[\"1003150001/500000000000\",\"9/100\"],\"band\":[\"997817811/250000000000\",\"9/100\"],\"selected\":[\"997817811/250000000000\",\"1671/25000\"],\"strict\":[true,false],\"material\":[true,false]},{\"n\":\"3/5\",\"U\":\"8\",\"T\":\"8\",\"prior\":[\"91/5000\",\"38083/500000\"],\"coarse\":[\"945402061/62500000000\",\"9/100\"],\"band\":[\"652039457/31250000000\",\"9/100\"],\"selected\":[\"652039457/31250000000\",\"38083/500000\"],\"strict\":[true,false],\"material\":[true,false]},{\"n\":\"7/8\",\"U\":\"6\",\"T\":\"1\",\"prior\":[\"0\",\"75641/500000\"],\"coarse\":[\"17277/500000000000\",\"49/256\"],\"band\":[\"2152551/1000000000000\",\"49/256\"],\"selected\":[\"2152551/1000000000000\",\"75641/500000\"],\"strict\":[true,false],\"material\":[false,false]},{\"n\":\"7/8\",\"U\":\"6\",\"T\":\"2\",\"prior\":[\"0\",\"77877/500000\"],\"coarse\":[\"23911789/125000000000\",\"49/256\"],\"band\":[\"309746623/250000000000\",\"49/256\"],\"selected\":[\"309746623/250000000000\",\"77877/500000\"],\"strict\":[true,false],\"material\":[true,false]},{\"n\":\"7/8\",\"U\":\"6\",\"T\":\"4\",\"prior\":[\"11213/500000\",\"168917/1000000\"],\"coarse\":[\"9032539857/1000000000000\",\"49/256\"],\"band\":[\"129999167/6250000000\",\"49/256\"],\"selected\":[\"11213/500000\",\"168917/1000000\"],\"strict\":[false,false],\"material\":[false,false]},{\"n\":\"7/8\",\"U\":\"6\",\"T\":\"8\",\"prior\":[\"48223/500000\",\"179319/1000000\"],\"coarse\":[\"48235874707/1000000000000\",\"49/256\"],\"band\":[\"70206605087/1000000000000\",\"49/256\"],\"selected\":[\"48223/500000\",\"179319/1000000\"],\"strict\":[false,false],\"material\":[false,false]},{\"n\":\"1\",\"U\":\"2\",\"T\":\"1\",\"prior\":[\"12351/500000\",\"1/4\"],\"coarse\":[\"341197/3906250000\",\"1/4\"],\"band\":[\"920409183/1000000000000\",\"1/4\"],\"selected\":[\"12351/500000\",\"1/4\"],\"strict\":[false,false],\"material\":[false,false]},{\"n\":\"1\",\"U\":\"2\",\"T\":\"2\",\"prior\":[\"32943/500000\",\"1/4\"],\"coarse\":[\"9958824931/1000000000000\",\"1/4\"],\"band\":[\"5903550519/200000000000\",\"1/4\"],\"selected\":[\"32943/500000\",\"1/4\"],\"strict\":[false,false],\"material\":[false,false]},{\"n\":\"1\",\"U\":\"2\",\"T\":\"4\",\"prior\":[\"37989/250000\",\"1/4\"],\"coarse\":[\"8966758727/125000000000\",\"1/4\"],\"band\":[\"56617491919/500000000000\",\"1/4\"],\"selected\":[\"37989/250000\",\"1/4\"],\"strict\":[false,false],\"material\":[false,false]},{\"n\":\"1\",\"U\":\"2\",\"T\":\"8\",\"prior\":[\"200603/1000000\",\"1/4\"],\"coarse\":[\"75394196647/500000000000\",\"1/4\"],\"band\":[\"22838407093/125000000000\",\"1/4\"],\"selected\":[\"200603/1000000\",\"1/4\"],\"strict\":[false,false],\"material\":[false,false]},{\"n\":\"1\",\"U\":\"4\",\"T\":\"1\",\"prior\":[\"0\",\"1/4\"],\"coarse\":[\"11846381/1000000000000\",\"1/4\"],\"band\":[\"127434813/1000000000000\",\"1/4\"],\"selected\":[\"127434813/1000000000000\",\"1/4\"],\"strict\":[true,false],\"material\":[false,false]},{\"n\":\"1\",\"U\":\"4\",\"T\":\"2\",\"prior\":[\"3933/100000\",\"1/4\"],\"coarse\":[\"3776873343/1000000000000\",\"1/4\"],\"band\":[\"2383593221/200000000000\",\"1/4\"],\"selected\":[\"3933/100000\",\"1/4\"],\"strict\":[false,false],\"material\":[false,false]},{\"n\":\"1\",\"U\":\"4\",\"T\":\"4\",\"prior\":[\"62589/500000\",\"1/4\"],\"coarse\":[\"46873433893/1000000000000\",\"1/4\"],\"band\":[\"38728391099/500000000000\",\"1/4\"],\"selected\":[\"62589/500000\",\"1/4\"],\"strict\":[false,false],\"material\":[false,false]},{\"n\":\"1\",\"U\":\"4\",\"T\":\"8\",\"prior\":[\"93733/500000\",\"1/4\"],\"coarse\":[\"126404464773/1000000000000\",\"1/4\"],\"band\":[\"38919745169/250000000000\",\"1/4\"],\"selected\":[\"93733/500000\",\"1/4\"],\"strict\":[false,false],\"material\":[false,false]},{\"n\":\"1\",\"U\":\"8\",\"T\":\"1\",\"prior\":[\"0\",\"79659/500000\"],\"coarse\":[\"43409/200000000000\",\"1/4\"],\"band\":[\"468469/200000000000\",\"1/4\"],\"selected\":[\"468469/200000000000\",\"79659/500000\"],\"strict\":[true,false],\"material\":[false,false]},{\"n\":\"1\",\"U\":\"8\",\"T\":\"2\",\"prior\":[\"0\",\"16893/100000\"],\"coarse\":[\"519219141/1000000000000\",\"1/4\"],\"band\":[\"1696159747/1000000000000\",\"1/4\"],\"selected\":[\"1696159747/1000000000000\",\"16893/100000\"],\"strict\":[true,false],\"material\":[true,false]},{\"n\":\"1\",\"U\":\"8\",\"T\":\"4\",\"prior\":[\"2159/31250\",\"39301/200000\"],\"coarse\":[\"9324492611/500000000000\",\"1/4\"],\"band\":[\"32547373681/1000000000000\",\"1/4\"],\"selected\":[\"2159/31250\",\"39301/200000\"],\"strict\":[false,false],\"material\":[false,false]},{\"n\":\"1\",\"U\":\"8\",\"T\":\"8\",\"prior\":[\"78493/500000\",\"219989/1000000\"],\"coarse\":[\"85741350589/1000000000000\",\"1/4\"],\"band\":[\"108574294239/1000000000000\",\"1/4\"],\"selected\":[\"78493/500000\",\"219989/1000000\"],\"strict\":[false,false],\"material\":[false,false]},{\"n\":\"1\",\"U\":\"12\",\"T\":\"1\",\"prior\":[\"0\",\"103079/1000000\"],\"coarse\":[\"159/40000000000\",\"1/4\"],\"band\":[\"5363/125000000000\",\"1/4\"],\"selected\":[\"5363/125000000000\",\"103079/1000000\"],\"strict\":[true,false],\"material\":[false,false]},{\"n\":\"1\",\"U\":\"12\",\"T\":\"2\",\"prior\":[\"0\",\"114887/1000000\"],\"coarse\":[\"2816769/40000000000\",\"1/4\"],\"band\":[\"231164779/1000000000000\",\"1/4\"],\"selected\":[\"231164779/1000000000000\",\"114887/1000000\"],\"strict\":[true,false],\"material\":[false,false]},{\"n\":\"1\",\"U\":\"12\",\"T\":\"4\",\"prior\":[\"14541/500000\",\"2417/15625\"],\"coarse\":[\"442037939/62500000000\",\"1/4\"],\"band\":[\"12634562527/1000000000000\",\"1/4\"],\"selected\":[\"14541/500000\",\"2417/15625\"],\"strict\":[false,false],\"material\":[false,false]},{\"n\":\"1\",\"U\":\"12\",\"T\":\"8\",\"prior\":[\"27381/250000\",\"23981/125000\"],\"coarse\":[\"1400656459/25000000000\",\"1/4\"],\"band\":[\"18109441489/250000000000\",\"1/4\"],\"selected\":[\"27381/250000\",\"23981/125000\"],\"strict\":[false,false],\"material\":[false,false]}]")
kf={F(1):F('1.62113894'),F('.3'):F('.93884351'),F('.6'):F('1.437416399'),F('.875'):F('1.607771556')}
def eb(x):
 a,b=expgrid(x);return F(a,G),F(b,G)
def ceilgrid(x,d):return F(ce(x*d),d)
def floorgrid(x,d):return F(fl(x*d),d)
def solve(A,b):
 m=len(b);n=len(A[0]);M=[list(map(F,r))+[F(v)] for r,v in zip(A,b)];k=0;ix=[]
 for j in range(n):
  z=next((i for i in range(k,m)if M[i][j]),None)
  if z is None:continue
  M[k],M[z]=M[z],M[k];v=M[k][j];M[k]=[x/v for x in M[k]]
  for i in range(m):
   if i!=k and M[i][j]:
    v=M[i][j];M[i]=[x-v*y for x,y in zip(M[i],M[k])]
  ix.append(j);k+=1
  if k==m:break
 if len(ix)!=n or any(not any(r[:-1]) and r[-1] for r in M):return None
 return [M[i][-1] for i in range(n)]
classes=list(combinations(range(3),2))+[(i,i)for i in range(3)]
ns=[F(a+b,2)for a,b in classes];ds=[F(int(a==2)+int(b==2),2)for a,b in classes]
obj={'C':[a*b for a,b in classes],'mismatch':[int(a!=b) for a,b in classes],'gradient2':[(a-b)**2 for a,b in classes],'DH':[int((a,b)==(0,2))for a,b in classes],'DD':[int(a==b==2)for a,b in classes],'SS':[int(a==b==1)for a,b in classes]}
def vertices(l,n,dlo,dhi):
 M=1-sum(l);N=n-sum(x*y for x,y in zip(l,ns));D=sum(x*y for x,y in zip(l,ds))
 out=[]
 for k in (1,2,3):
  for ix in combinations(range(6),k):
   for target in ([None] if k<3 else [])+[dlo,dhi]:
    A=[[1]*k,[ns[i]for i in ix]];b=[M,N]
    if target is not None:A.append([ds[i]for i in ix]);b.append(target-D)
    y=solve(A,b)
    if y is None or min(y)<0:continue
    v=l[:]
    for i,x in zip(ix,y):v[i]+=x
    dv=sum(x*y for x,y in zip(v,ds))
    assert sum(v)==1 and sum(x*y for x,y in zip(v,ns))==n
    if dlo<=dv<=dhi:out.append(v)
 assert out
 return out
def calc(n,U,T,band):
 f=n/2;k=kf[n]/2 if band else 4*f
 xl=f/(1-f)*eb(-k/f/T)[0];xu=f/(1-f)*eb((k+U*f)/(1-f)/T)[1]
 H=2*sqrtup(F(3));co=(eb(H/T)[1]+eb(-H/T)[1])/2;factor=1/co**2
 # exact local dimer sector spectra. Use √(U²+16) upper/lower, energies lower for trace upper
 x=U*U+16;su=sqrtup(x);sl=su-F(2,10**12);assert sl*sl<=x<=su*su
 z={}
 for a,b in product(range(3),repeat=2):
  if a==b==0:e=[F(0)]
  elif a==b==2:e=[2*U]
  elif a==b==1:e=[F(0),U,(U-su)/2,(U+sl)/2]
  elif a+b==3:e=[U-1,U+1]
  elif a+b==1:e=[F(-1),F(1)]
  else:e=[F(0)]
  z[a,b]=sum(eb(-E/T)[1]for E in e)
 def images(a,b):
  out=[(a,b,F(0)),(b,a,F(0))]
  if n==1:out.extend([(2-a,2-b,U*(2-a-b)),(2-b,2-a,U*(2-a-b))])
  return out
 den={}
 for a,b in product(range(3),repeat=2):
  den[a,b]=0
  for c,d in product(range(3),repeat=2):
   w=min(eb((sa-sc)/T)[1]*xu**(max(0,cc-aa)+max(0,dd-bb))*xl**(-max(0,aa-cc)-max(0,bb-dd))for aa,bb,sa in images(a,b)for cc,dd,sc in images(c,d))
   den[a,b]+=z[c,d]*w
 assert all(den[a,b]==den[b,a] for a,b in den)
 p=[F(0)]*6;individual=[]
 for bits in product([0,1],repeat=4):
  a=bits[0]+bits[2];b=bits[1]+bits[3];D=bits[0]*bits[1]+bits[2]*bits[3]
  m0=bits[0]+bits[1];m1=bits[2]+bits[3]
  lo=factor*eb(-U*D/T)[0]/den[a,b]
  p[classes.index(tuple(sorted((m0,m1))))]+=lo
  individual.append((bits,lo))
 # each pure spin singlet or triplet m=0 has E_R=0, fixed local species (1,1), other triplets have (2,0),(0,2)
 sing=factor/den[1,1];trip=sing+factor/den[2,0]+factor/den[0,2]
 assert sum(p)<=1 and p[classes.index((1,1))]==sing+trip
 # local total fixed spin reduced matrix block eigenvalue lower with arbitrary normalized state: H_R max from same exact sector spectra, not needed for observable.
 return [floorgrid(x,10**12)for x in p],floorgrid(sing,10**12),floorgrid(trip,10**12)
out=[]
for row in prior:
 n,U,T=map(F,[row['n'],row['U'],row['T']]);l,u=map(F,row['selected']);l0,u0=map(F,row['prior'])
 # matched baseline without new one-site D, to isolate bond correction also compare with same current D
 bas=vertices([F(0)]*6,n,l,u)
 p,s,t=calc(n,U,T,True);co,ss,tt=calc(n,U,T,False)
 assert all(x>=y for x,y in zip(p,co))
 now=vertices(p,n,l,u)
 vals={}
 for key,w in obj.items():
  def span(A):
   a=[sum(x*y for x,y in zip(v,w)) for v in A];return [floorgrid(min(a),10**12),ceilgrid(max(a),10**12)]
  a,b=span(bas),span(now);assert b[0]>=a[0] and b[1]<=a[1]
  vals[key]=[list(map(str,a)),list(map(str,b))]
 # singlet, triplet caps from total SS upper minus other floor
 ssU=F(vals['SS'][1][1]);ssbase=F(vals['SS'][0][1])
 vals['singlet']=[['0',str(ssbase)],[str(s),str(ssU-t)]]
 vals['triplet']=[['0',str(ssbase)],[str(t),str(ssU-s)]]
 assert s<=ssU-t
 out.append(dict(n=str(n),U=str(U),T=str(T),classes=classes,p=list(map(str,p)),coarse=list(map(str,co)),D=[str(l),str(u)],bounds=vals))
print('SUMMARY',len(out))
for key in list(obj)+['singlet','triplet']:
 a=[(list(map(F,r['bounds'][key][0])),list(map(F,r['bounds'][key][1])))for r in out]
 print(key,sum(b[0]>a[0] for a,b in a),sum(b[1]<a[1] for a,b in a),sum(b[0]-a[0]>=F(1,1000)for a,b in a),sum(a[1]-b[1]>=F(1,1000)for a,b in a))
print('ROWS '+json.dumps(out,separators=(',',':')))

# Direct local CAR dimer spectrum and spin singlet/triplet verification; site-major [u0,d0,u1,d1].
def op(s,i,j):
 if not(s>>j&1) or (s>>i&1 and i!=j):return None
 if i==j:return s,1
 a=(-1)**((s&((1<<j)-1)).bit_count());t=s^(1<<j)
 b=(-1)**((t&((1<<i)-1)).bit_count());return t^(1<<i),a*b
def dense(terms):
 A=[[F(0)]*16 for _ in range(16)]
 for s in range(16):
  for i,j,v in terms:
   x=op(s,i,j)
   if x:A[x[0]][s]+=v*x[1]
 return A
def mm(A,B):return [[sum(x*y for x,y in zip(a,b))for b in zip(*B)]for a in A]
def charpoly(A):
 m=len(A);B=[[F(int(i==j))for j in range(m)]for i in range(m)];co=[F(1)]
 for k in range(1,m+1):
  B=mm(A,B);c=-sum(B[i][i]for i in range(m))/k;co.append(c)
  for i in range(m):B[i][i]+=c
 return co
def pol(A,B):
 out=[F(0)]*(len(A)+len(B)-1)
 for i,a in enumerate(A):
  for j,b in enumerate(B):out[i+j]+=a*b
 return out
for U in [2,4,6,8,12]:
 H=dense([(i,j,-1)for i,j in [(0,2),(2,0),(1,3),(3,1)]])
 for s in range(16):H[s][s]+=U*sum((s>>i&3)==3 for i in (0,2))
 for a,b in product(range(3),repeat=2):
  st=[s for s in range(16)if (s&5).bit_count()==a and (s&10).bit_count()==b]
  assert all(H[s][t]==0 for s in st for t in range(16) if t not in st)
  A=[[H[s][t]for t in st]for s in st];cp=charpoly(A)
  if a==b==0 or a+b==2 and a!=b:cp0=[1,0]
  elif a==b==2:cp0=[1,-2*U]
  elif a==b==1:cp0=pol(pol([1,0],[1,-U]),[1,-U,-4])
  elif a+b==1:cp0=[1,0,-1]
  else:cp0=[1,-2*U,U*U-1]
  assert cp==cp0
 # singlet/triplet m0 linear combinations of basis indices 6 and9; both diagonal and cross zero within H
 assert H[6][6]==H[9][9]==H[6][9]==H[9][6]==0
 Splus=dense([(0,1,1),(2,3,1)])
 assert (Splus[5][6],Splus[5][9]) in [(1,1),(-1,-1)]
 assert H[5][5]==H[10][10]==0
for L in [4,6,12]:
 N=lambda x,y:{((x+dx)%L,(y+dy)%L)for dx,dy in [(1,0),(-1,0),(0,1),(0,-1)]}
 a,b=(0,0),(1,0);P=N(*a)-{b};Q=N(*b)-{a};assert len(P)==len(Q)==3 and P.isdisjoint(Q)
# negative control: total bath-count dephasing does NOT imply per-star dephasing.
# Single σ with region modes0,1 and bath2,3. Two different B flips may cancel total bath-count change.
B1=dense([(0,2,1),(2,0,1)]);B2=dense([(1,3,1),(3,1,1)])
BB=mm(B1,B2);assert BB==mm(B2,B1)
assert abs(BB[6][9])==1 and (6&12).bit_count()==(9&12).bit_count()==1
# Individual bath-mode count differs, could not discard term when A_rest mixes those modes.
assert bool(6&4)!=bool(9&4)
print("45 exact dimer CAR characteristic polynomials, spin ladder and 3 seam controls, total-vs-individual dephasing counterexample PASS")
