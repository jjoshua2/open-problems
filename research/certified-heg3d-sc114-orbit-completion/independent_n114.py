#!/usr/bin/env python3
"""Independent N114 projection and representative excitation-generation plus full GMP replay.
No operator selection/optimization. All frozen sources verified before use."""
from itertools import product,combinations
from collections import Counter,defaultdict,deque
from pathlib import Path
from fractions import Fraction as F
import hashlib,os,subprocess,time,bisect,json
ROOT=Path('qmbl_sc_cid66_114');P=ROOT/'n114_c14_12k';N=114
basis_bytes=(P/'det_basis.txt').read_bytes()
assert hashlib.sha256(basis_bytes).hexdigest()=='3fe16ab27d9674a8175118550485a4b2a2cf59d8f71aaefa43eabf0fe47fa35c'
K=251
k=sorted(((x,y,z)for x,y,z in product(range(-3,4),repeat=3)if x*x+y*y+z*z<=14),key=lambda q:(sum(x*x for x in q),q))
assert len(k)==K
ix={x:i for i,x in enumerate(k)}
ke=[sum(x*x for x in v)for v in k]
assert ke[56]<ke[57]
old=[tuple(map(int,s.split()))for s in basis_bytes.decode().splitlines()]
assert len(old)==12001 and len(set(old))==12001
for d in old:
 assert len(d)==N and tuple(sorted(set(d)))==d and d[0]>=0 and d[-1]<2*K
 assert sum(i<K for i in d)==57
 assert all(sum(k[i%K][q]for i in d)==0 for q in range(3))
ref=tuple(list(range(57))+list(range(K,K+57)));assert old[0]==ref
# Independent permutation parity: cycle decomposition of position permutation, not popcount/inversion.
def act(d,p):
 images=[p[x]for x in d];dest=tuple(sorted(images));rank={x:i for i,x in enumerate(dest)};r=[rank[x]for x in images]
 visited=bytearray(len(r));cycles=0
 for i in range(len(r)):
  if visited[i]:continue
  cycles+=1;j=i
  while not visited[j]:visited[j]=1;j=r[j]
 return dest,(-1 if (len(r)-cycles)&1 else 1)
def gen(f,swap=0):
 p=[ix[f(x)]for x in k]
 return tuple(p[i%K]+K*((i//K)^swap)for i in range(2*K))
gens=[gen(lambda x:(x[1],x[0],x[2])),gen(lambda x:(x[0],x[2],x[1]))]
for a in range(3):
 gens.append(gen(lambda x,a=a:tuple(-v if j==a else v for j,v in enumerate(x))))
gens.append(gen(lambda x:x,1))
chars=[]
for g in gens:
 d,s=act(ref,g);assert d==ref;chars.append(s)
# Generate full group by composition and exact character multiplication, check all 96 elements and HF sign.
identity=tuple(range(2*K));group={identity:1};todo=deque([identity])
while todo:
 p=todo.popleft();chi=group[p]
 for g,s in zip(gens,chars):
  q=tuple(g[x]for x in p);z=chi*s
  if q in group:assert group[q]==z
  else:group[q]=z;todo.append(q)
assert len(group)==96
for g,s in group.items():assert act(ref,g)==(ref,s)
print('six-generator group character 96 exact stabilizers of HF PASS',chars,flush=True)
# Independently derive orbits by signed BFS; collisions must agree, no invalid-sign stabilizer.
start=time.monotonic();oldset=set(old);seen=set();orbs=[]
for d in old:
 if d in seen:continue
 O={d:1};todo=deque([d])
 while todo:
  p=todo.popleft();u=O[p]
  for g,s in zip(gens,chars):
   e,t=act(p,g);z=u*s*t
   if e in O:assert O[e]==z
   else:O[e]=z;todo.append(e)
 assert not(set(O)&seen) and 96%len(O)==0
 # all group images (explicit permutation and stabilizer character) independently agree
 for g,s in group.items():
  e,t=act(d,g);assert O[e]==s*t
 seen|=set(O)
 orbs.append((d,O))
assert len(orbs)==170 and len(seen)==12109
inc=[(len(O),len(set(O)&oldset),sum(i%K>=57 for i in d))for d,O in orbs if len(set(O)&oldset)!=len(O)]
assert sorted(inc)==[(96,42,2),(96,42,2)]
print('BFS closure',len(orbs),len(seen),len(seen-oldset),inc,'seconds',time.monotonic()-start,flush=True)
def nearest(sum0,n):
 # independent signed ties-even without Fraction round.
 sg=-1 if sum0<0 else 1;a,b=divmod(abs(sum0),n)
 if 2*b>n or (2*b==n and a&1):a+=1
 return sg*a
def bit(d):return sum(1<<i for i in d)
Bset={bit(d)for d in seen};assert len(Bset)==len(seen)
states={}
for tag,h in [('1','a2b86ee5840a257569d251fb9166c4a44ca49b3ac5e9409fbbacec561a6b01fd'),('05','cddbba61cc883a7aa6341205aa5e9ab88daed4aa867619908b5bb17a0cce5a99')]:
 raw=(P/('coefficients'+tag+'.txt')).read_bytes();assert hashlib.sha256(raw).hexdigest()==h
 amp=list(map(int,raw.decode().split()));assert len(amp)==len(old)
 D=dict(zip(old,amp));B={}
 for d,O in orbs:
  a=nearest(sum(s*D.get(e,0)for e,s in O.items()),len(O))
  for e,s in O.items():B[e]=s*a
 assert set(B)==seen
 # All generator signs for full rounded state; original/truncated mismatch explicitly measured.
 for g,s in zip(gens,chars):
  for e,c in B.items():
   v,z=act(e,g);assert B[v]==s*z*c
 T={d:B[d]for d in old}
 mismatch=[]
 for tagname,C in [('old',D),('trunc',T)]:
  g=gens[0];sg=chars[0];miss=bad=0
  for d,c in C.items():
   e,z=act(d,g);miss+=e not in C;bad+=C.get(e,0)!=sg*z*c
  mismatch.append((tagname,miss,bad))
 assert mismatch[0][1:]==(12,11908 if tag=='1'else 11894)
 assert mismatch[1][1]>0 and mismatch[1][2]>0
 states[tag]=(D,B,T);print(tag,'rounding and complete signs PASS',mismatch,flush=True)
# Independent Slater-Condon representative directed row by GENERATING momentum/spin-preserving double excitations, not comparing all target bits.
# Full unordered pair group indexed by total momentum and first-species count.
ks=[k[i%K]for i in range(2*K)];sp=[i//K for i in range(2*K)]
def key(i,j):return (*[ks[i][l]+ks[j][l]for l in range(3)],sp[i]+sp[j])
groups=defaultdict(list);keys={}
for i,j in combinations(range(2*K),2):
 z=key(i,j);keys[i,j]=z
 groups[z].append((i,j,(1<<i)|(1<<j)))
def shell(i,j):
 return sum((x-y)**2 for x,y in zip(ks[i],ks[j]))
def sign(d,i,j,a,b):
 # independent literal ordered CAR via bisect sorted list positions.
 r=list(d);par=0
 for v in (i,j):
  q=bisect.bisect_left(r,v);assert r[q]==v
  par^=q&1;r.pop(q)
 for v in (b,a):
  q=bisect.bisect_left(r,v);assert q==len(r)or r[q]!=v
  par^=q&1;r.insert(q,v)
 return (-1 if par else 1),bit(r)
maps={tag:{bit(x):v for x,v in B.items()} for tag,(D,B,T) in states.items()}
acc={tag:[0,0,Counter()]for tag in states};weighted=0;tested=0;found=0;start=time.monotonic()
for d,O in orbs:
 x=bit(d);M=len(O);kin=sum(ke[j%K]for j in d);coeff={tag:maps[tag][x]for tag in maps}
 diag=Counter()
 for i,j in combinations(d,2):
  if sp[i]==sp[j]:diag[shell(i,j)]-=1
 for tag,c in coeff.items():
  z=M*c*c;acc[tag][0]+=z;acc[tag][1]+=z*kin
  for m,v in diag.items():acc[tag][2][m]+=z*v
 seen_targets=set()
 for i,j in combinations(d,2):
  rest=x^((1<<i)|(1<<j))
  for a,b,y in groups[keys[i,j]]:
   tested+=1
   if x&y:continue
   e=rest|y
   if e not in Bset:continue
   assert e not in seen_targets;seen_targets.add(e);found+=1
   direct=shell(a,i)if sp[a]==sp[i]and sp[b]==sp[j]else 0
   exch=shell(a,j)if sp[a]==sp[j]and sp[b]==sp[i]else 0
   if direct==exch:continue
   s,end=sign(d,i,j,a,b);assert end==e
   weighted+=M
   for tag,c in coeff.items():
    z=M*s*c*maps[tag][e]
    if direct:acc[tag][2][direct]+=z
    if exch:acc[tag][2][exch]-=z
print('independent generated pair candidates',tested,'matched rep doubles',found,'weighted nonzero directed',weighted,'seconds',time.monotonic()-start,flush=True)
assert weighted==860568
LOGS=json.loads("{\"1old\":\"12001 9999999999944034122085 3972633867849861487108560\\n1 -2526097938821382363359084\\n2 -4392165677735873665789973\\n3 -2111050842552276055932074\\n4 -1379050439395202694917020\\n5 -4309404023934956202045102\\n6 -4318766104386273926036217\\n8 -1560165286336188838322576\\n9 -2986062238999006104896095\\n10 -2399500891593694113358812\\n11 -1407751048458588720470795\\n12 -556162892836315931772416\\n13 -942092526466102759353909\\n14 -1902570046052495755252214\\n16 -299776334370486008833336\\n17 -433048209749197928371607\\n18 -717640231245569920568914\\n19 28170586397712477228611\\n20 -233652331202151236724636\\n21 25215373801867454167205\\n22 -1705826810150008292496\\n24 1260102663938799616669\\n25 7507834684104574444315\\n26 12631286477417569032445\\n27 2063037585604803621944\\n29 953814720550698409736\\n30 -469375010334841254626\\n32 -40637756330414513502\\n33 -43873782873445404284\\n34 -43963772987222274493\\n35 -31250319850570901386\\n36 -33361889678930323253\\n37 -35639113949346723809\\n38 -20115334871328114016\\n40 -3588995568442337102\\n\",\"05old\":\"12001 9999999999931588812305 3968182832974895161096444\\n1 -2509217421526529448253355\\n2 -4323648951223691256123085\\n3 -2109509371460114327489529\\n4 -1379251066175563100557494\\n5 -4308346392148198186423994\\n6 -4318966899283880396261476\\n8 -1559966395709467372420155\\n9 -2985972512363242268326651\\n10 -2399520602974234238329212\\n11 -1409647677797171149671872\\n12 -556760426907577579477750\\n13 -943010888498953962329928\\n14 -1904354308308628308042732\\n16 -299820324347924537820457\\n17 -435649254453365823716177\\n18 -717176778263257291355377\\n19 25798476067770140298239\\n20 -234479796639153699253106\\n21 24404411020543057877240\\n22 -978612872423577784958\\n24 1219810823174510818719\\n25 6465500484951085193027\\n26 10173126854019378042176\\n27 1897859835328012360794\\n29 886411378586133543180\\n30 -257469806261179277850\\n32 -22325360658342541508\\n33 -26039551453875032792\\n34 -24207795135597503844\\n35 -17978032627369483992\\n36 -17965075877632397855\\n37 -19928632185051210572\\n38 -10854914949809161548\\n40 -2155883979365507372\\n\",\"1base\":\"12109 9996129854824604419593 3971054864547632717282124\\n1 -2525281099888475189527320\\n2 -4390634546554642476779448\\n3 -2110265197580629308520992\\n4 -1378520579452917055629978\\n5 -4307759195484893737424784\\n6 -4317110778867051172440864\\n8 -1559565495573188048797068\\n9 -2984916781560845586977340\\n10 -2398576020912970465939728\\n11 -1407189871954582728814704\\n12 -555942296948909295121320\\n13 -941713249068734337568800\\n14 -1901811499533394899035808\\n16 -299660231776016585285550\\n17 -432835348004089366523616\\n18 -717357710523398380614552\\n19 28186064930353075417968\\n20 -233555578268339301457440\\n21 25230856053872595534432\\n22 -1698089787353466214128\\n24 1267838386310300431944\\n25 7515571065652972516272\\n26 12650625084456905014656\\n27 2063038719601475059152\\n29 957682123135093194048\\n30 -461640977052755436672\\n32 -36770863470605483760\\n33 -43873783447456770144\\n34 -40096880068613889456\\n35 -31250320197697344672\\n36 -33361889586046583880\\n37 -35639114040644243760\\n38 -20115334695569061936\\n40 -3588995486817611736\\n\",\"05base\":\"12109 9998289124872016071886 3967484799505890286949412\\n1 -2508856353929512391821380\\n2 -4322972233997581760575056\\n3 -2109162062007454435944880\\n4 -1379016827896000150969092\\n5 -4307619266238423518144448\\n6 -4318235114229415673650080\\n8 -1559701235327387738722272\\n9 -2985466128140890753225992\\n10 -2399111731385182501613472\\n11 -1409399599654812894273744\\n12 -556662907573822728469520\\n13 -942843222043303801214160\\n14 -1904018977360396777974528\\n16 -299768998511526809671860\\n17 -435555155528588610249312\\n18 -717051884465515744894512\\n19 25805319136266707302896\\n20 -234437024960204572052640\\n21 24411254915878029633984\\n22 -975191862130572188160\\n24 1223231562895806589632\\n25 6468921399874933190196\\n26 10181678541007688740992\\n27 1897860070402952759136\\n29 888121652234084237616\\n30 -254049420235494880992\\n32 -20615191743993875952\\n33 -26039551499758072416\\n34 -22497626219513704848\\n35 -17978032635410710656\\n36 -17965075846754490792\\n37 -19928632182588424944\\n38 -10854914909232498480\\n40 -2155883965919634816\\n\",\"1truncated\":\"12001 9994438119521549455803 3970364636543986292055804\\n1 -2524878634843246943834454\\n2 -4387792706442915845147902\\n3 -2109883491131073575374182\\n4 -1378284224076992089479314\\n5 -4307007990062127058848834\\n6 -4316350549691818921057146\\n8 -1559284231720225104907614\\n9 -2984396080494950371273308\\n10 -2398154038445653847566638\\n11 -1406944570335639759065154\\n12 -555845868036635162185290\\n13 -941547459009034951117380\\n14 -1901479919413996126132968\\n16 -299609479716924936371850\\n17 -432742302562421343515166\\n18 -717234213846275368257882\\n19 28192831871565295273128\\n20 -233513284885762927362690\\n21 25237622995084815389592\\n22 -1694706316747356286548\\n24 1271221856916410359524\\n25 7518954536259082443852\\n26 12659083760972179833606\\n27 2063038719601475059152\\n29 959373858438148157838\\n30 -458257506446645509092\\n32 -35079128167550519970\\n33 -43873783447456770144\\n34 -38405144765558925666\\n35 -31250320197697344672\\n36 -33361889586046583880\\n37 -35639114040644243760\\n38 -20115334695569061936\\n40 -3588995486817611736\\n\",\"05truncated\":\"12001 9997540931540574080566 3967179536626661954490852\\n1 -2508674735153477843683596\\n2 -4321131887779362833924000\\n3 -2108987795550475271092288\\n4 -1378912096830508801560196\\n5 -4307284998673395122381424\\n6 -4317897848551571246009904\\n8 -1559576097443773256864184\\n9 -2985234333204566503407888\\n10 -2398924595966036197491840\\n11 -1409291111621753805532344\\n12 -556620260553930534964280\\n13 -942769899096822486064800\\n14 -1903872331467434147675808\\n16 -299746552711583549932260\\n17 -435514004895359300726712\\n18 -716997266352320479528152\\n19 25808311909592475268176\\n20 -234418320126918522269640\\n21 24414247689203797599264\\n22 -973695475467688205520\\n24 1224727949558690572272\\n25 6470417786537817172836\\n26 10185419507664898697592\\n27 1897860070402952759136\\n29 888869845565526228936\\n30 -252553033572610898352\\n32 -19866998412551884632\\n33 -26039551499758072416\\n34 -21749432888071713528\\n35 -17978032635410710656\\n36 -17965075846754490792\\n37 -19928632182588424944\\n38 -10854914909232498480\\n40 -2155883965919634816\\n\"}")
def stream(Z,T,V,n):
 return f'{n} {Z} {T}\n'+''.join(f'{j} {V[j]}\n' for j in sorted(V) if V[j])
for tag in states:
 Z,T,V=acc[tag];B=states[tag][1]
 assert Z==sum(x*x for x in B.values()) and T==sum(z*z*sum(ke[i%K]for i in d)for d,z in B.items())
 assert stream(Z,T,V,len(B))==LOGS[tag+'base']
 print(tag,'independent excitation-generated representative exact stream PASS',flush=True)
# Replay full old/base/truncated determinant-pair contract from independently constructed coefficients.
assert hashlib.sha256((ROOT/'independent_sc.cpp').read_bytes()).hexdigest()=='99eabe6103f90e54222d5561f8ed2d5859498ecd84247ac680c2b3f002197d54'
def mem(name,data):
 fd=os.memfd_create(name);i=0
 while i<len(data):
  n=os.write(fd,data[i:]);assert n>0;i+=n
 os.lseek(fd,0,0);return fd
for tag,st in states.items():
 for name,B in zip(('old','base','truncated'),st):
  basis=old+sorted(set(B)-oldset);assert len(basis)==len(B)
  a=mem('basis',('\n'.join(' '.join(map(str,d))for d in basis)+'\n').encode())
  b=mem('amp',('\n'.join(str(B[d])for d in basis)+'\n').encode())
  t=time.monotonic()
  r=subprocess.run([str(ROOT/'independent_sc'),'14',f'/proc/self/fd/{a}',f'/proc/self/fd/{b}','114'],pass_fds=(a,b),capture_output=True,text=True);os.close(a);os.close(b)
  assert r.returncode==0 and r.stdout==LOGS[tag+name]
  print(tag,name,'independent-coeff full GMP exact PASS',r.stderr.strip(),'elapsed',time.monotonic()-t,flush=True)
# Alternative directed bounds using a tighter rational Machin pi, integer cube root.
def atan(n,m):return sum(F((-1)**i,(2*i+1)*n**(2*i+1))for i in range(m))
piL=16*atan(5,46)-4*atan(239,19);piU=16*atan(5,47)-4*atan(239,18)
assert F('3.141592653589793238462643383279')<piL<piU<F('3.141592653589793238462643383280')
def icbrt(x):
 lo,hi=0,1
 while hi**3<=x:hi*=2
 while hi-lo>1:
  m=(hi+lo)//2
  if m**3<=x:lo=m
  else:hi=m
 return lo
Q=10**45
def box_cbrt(x):
 a=icbrt((x*Q**3).numerator//(x*Q**3).denominator)
 return F(a,Q),F(a+1,Q)
def interval(log,rs):
 a,*b=log.strip().splitlines();n,Z,T=map(int,a.split());V=sum(F(int(y),int(m)*Z)for m,y in map(str.split,b))
 L=box_cbrt(F(4*N,3)*piL)[0]*rs;U=box_cbrt(F(4*N,3)*piU)[1]*rs
 qK=F(2*T,Z)
 lo=qK*piL*piL/(U*U);hi=qK*piU*piU/(L*L)
 vals=[V/(piL*L),V/(piU*U)]
 lo=(lo+min(vals))/N+F('-2.837297480')/(2*L)
 hi=(hi+max(vals))/N+F('-2.837297479')/(2*U)
 g=10**12;return F((lo*g)//1,g),-F((-hi*g)//1,g)
X={key:interval(s,F(1,2)if key.startswith('05')else F(1))for key,s in LOGS.items()}
for tag in ('1','05'):
 assert X[tag+'base'][1]<X[tag+'old'][0]<X[tag+'old'][1]<X[tag+'truncated'][0]
 print(tag,'certified gain',X[tag+'old'][0]-X[tag+'base'][1],'control loss',X[tag+'truncated'][0]-X[tag+'old'][1])
print('all intervals',json.dumps({k:[str(x)for x in v]for k,v in X.items()},sort_keys=True))
