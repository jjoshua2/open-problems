#!/usr/bin/env python3
"""Independent held-out same-state representative shell regression for SC54/66.
No full baseline expensive replay; compare authenticated prior full GMP streams."""
from itertools import product,combinations
from pathlib import Path
from collections import Counter,deque
from fractions import Fraction as F
from hashlib import sha256
from time import monotonic
import bisect,json
K=251
k=sorted([(x,y,z)for x,y,z in product(range(-3,4),repeat=3)if x*x+y*y+z*z<=14],key=lambda q:(sum(t*t for t in q),q));ix={q:i for i,q in enumerate(k)}
ke=[sum(x*x for x in a)for a in k]
def bit(d):return sum(1<<i for i in d)
def act(d,p):
 a=[p[i]for i in d];e=tuple(sorted(a));rank={x:i for i,x in enumerate(e)};r=[rank[x]for x in a];seen=bytearray(len(r));cycles=0
 for i in range(len(r)):
  if seen[i]:continue
  cycles+=1;j=i
  while not seen[j]:seen[j]=1;j=r[j]
 return e,(-1 if (len(r)-cycles)&1 else 1)
def gen(f,swap=0):
 a=[ix[f(q)]for q in k];return tuple(a[i%K]+K*((i//K)^swap)for i in range(2*K))
g=[gen(lambda x:(x[1],x[0],x[2])),gen(lambda x:(x[0],x[2],x[1]))]
for a in range(3):g.append(gen(lambda x,a=a:tuple(-v if j==a else v for j,v in enumerate(x))))
g.append(gen(lambda x:x,1))
def read(p,want):
 r=p.read_bytes();assert sha256(r).hexdigest()==want;return r.decode()
def nearest(x,n):
 a,b=divmod(abs(x),n)
 if 2*b>n or 2*b==n and a&1:a+=1
 return -a if x<0 else a
LOG=json.loads("{\"54_1\":\"12891 10018657433626672087158 1092210470651501282881548\\n1 -1194709655122676491466436\\n2 -1742930142233992046940552\\n3 -815487650153229701610352\\n4 -558086305255785745267308\\n5 -1489385714244647557122192\\n6 -958152323610686083905024\\n8 -355162100647283604540888\\n9 -454297780036227534062844\\n10 52032079943446637751936\\n11 38763321122836565394192\\n12 -77915588760842629531056\\n13 23901507679974694934496\\n14 30595667673509659121184\\n16 -188747613532417356024\\n17 5541154045933861095456\\n18 1752715839896700946104\\n19 1970847467492724381072\\n20 -334731780415842618192\\n21 -473508684665682322272\\n22 652916277120778636464\\n24 -89528071674493015272\\n25 -89137869768679638384\\n26 -109225261360232016384\\n27 -23570265606016305136\\n29 -34844186556925694112\\n32 -5207938587539407368\\n33 -4855464873601901424\\n34 -2273297901438154800\\n36 -1136648950719077400\\n\",\"54_05\":\"12891 10007534299602282797374 1085654497259082358712796\\n1 -1170355880692772157060828\\n2 -1667729062519221319072272\\n3 -765070332537015347456896\\n4 -551876103198637721443188\\n5 -1472057658059898773375376\\n6 -956677539955027202381520\\n8 -356219657662541285651472\\n9 -459646308233284161601932\\n10 40501344438800472897888\\n11 30365485586809114250304\\n12 -78397291363661384596208\\n13 18043724651332095022032\\n14 23671472161071404570112\\n16 -100208075172035389200\\n17 4455545617778264539248\\n18 1358757392102217912552\\n19 1495416857307839906016\\n20 -163054367060188569936\\n21 -228243287691879205056\\n22 519741783948139300320\\n24 -42167411502361247256\\n25 -40607581747242743040\\n26 -49542206115246706272\\n27 -9803749390265902656\\n29 -15554009165015991552\\n32 -2177374956810417696\\n33 -2043513027116170176\\n34 -961754263889333808\\n36 -480877131944666904\\n\",\"66_1\":\"12157 9998052660460250368516 1570740237836010919556784\\n1 -1400653276885768759807632\\n2 -2260903245525170855545416\\n3 -1230331235092058377733152\\n4 -659331719131304147111760\\n5 -1921908490074832666522368\\n6 -1423001409776556785085888\\n8 -597218187983178733219560\\n9 -556284814407690001007904\\n10 -458793213120638084307504\\n11 -466905149608683886894080\\n12 -76367116198739969695448\\n13 32770545574384410348816\\n14 49767740685957439648896\\n16 -60035819147814303343080\\n17 20213409849431849061744\\n18 10265033373175524390312\\n19 1019657020442175273360\\n20 1137690206984770315608\\n21 2613350014991864623584\\n22 603814046174700845520\\n24 -190709638421296304208\\n25 280840843610016292128\\n26 600409108223690534832\\n27 -138987064906422535104\\n29 -74394369698253542304\\n30 -45386758113457030944\\n32 -2626777533059089680\\n33 -6522463861123662432\\n34 -4390505434616938080\\n35 -4355126568470066784\\n36 -3404951932258693656\\n37 -4607556583890168192\\n38 -2186141158879405248\\n40 -1093070579439702624\\n\"}")
REPS=json.loads("[[0,2,3,4,5,6,7,8,9,10,12,13,14,15,16,17,18,19,20,21,22,23,24,25,26,49,59,251,252,253,254,255,256,257,258,259,260,261,262,263,264,265,266,267,268,269,270,271,272,273,274,275,276,277],[0,2,3,4,5,6,7,8,9,10,11,12,13,14,15,16,17,18,19,20,21,22,23,24,25,26,62,251,252,253,254,255,256,257,258,259,260,261,262,263,264,265,266,267,268,269,271,272,273,274,275,276,277,316],[0,2,3,4,5,6,7,8,9,10,11,12,13,14,15,16,17,18,19,20,21,22,23,24,25,26,63,251,252,253,254,255,256,257,259,260,261,262,263,264,265,266,267,268,269,270,271,272,273,274,275,276,277,290],[0,2,3,4,5,6,7,8,9,10,11,12,13,14,15,16,17,18,19,20,21,22,23,24,25,26,62,251,252,253,254,255,256,257,258,259,260,261,263,264,265,266,267,268,269,270,271,272,273,274,275,276,277,296],[0,2,3,4,5,6,7,8,9,10,11,12,13,14,15,16,17,18,19,20,21,22,23,24,25,26,63,251,252,253,254,255,256,257,258,259,260,261,262,263,264,265,267,268,269,270,271,272,273,274,275,276,277,302],[0,1,3,4,5,6,7,8,9,10,11,12,13,14,15,16,17,18,19,20,21,22,23,24,25,26,63,251,252,253,254,255,256,257,258,259,260,261,262,263,264,265,266,267,268,269,270,271,272,273,274,275,277,331],[1,2,3,4,5,6,7,8,9,10,11,12,13,14,15,16,17,18,19,20,21,22,23,24,25,26,35,251,252,253,254,255,256,257,258,259,260,261,262,263,264,265,266,267,268,269,271,272,273,274,275,276,277,322],[1,2,3,4,5,6,7,8,9,10,11,12,13,14,15,16,17,18,19,20,21,22,23,24,25,26,38,251,252,253,254,255,256,257,259,260,261,262,263,264,265,266,267,268,269,270,271,272,273,274,275,276,277,295]]")
AMPS={'1':[139782948,166014280,157306808,167146835,154133918,-166762523,-170212103,-156517664],'05':[95491228,104062884,100447807,104572281,99114148,-104333398,-105949299,-100185747]}
for N in (54,66):
 begin=monotonic();tags=['1','05']if N==54 else['1'];P=Path('qmbl_sc_cid38_54/n54_c14_12k'if N==54 else 'qmbl_sc_cid66_114/n66_c14_12k')
 old=[tuple(map(int,l.split()))for l in read(P/'det_basis.txt',{54:'4db1d76ad183fc16bb4f8495fd12b8a98e70da3812c3d3955380220bd9883e94',66:'034f4de9649b5ee8a0f32dc142270bdb4764051b752bf42a44cfe7819c574264'}[N]).splitlines()]
 assert len(old)==len(set(old))==12001
 for d in old:
  assert len(d)==N and len(set(d))==N and sum(i<K for i in d)==N//2
  assert d==tuple(sorted(d)) and min(d)>=0 and max(d)<2*K
  assert all(sum(k[i%K][j]for i in d)==0 for j in range(3))
 ref=old[0];assert ref==tuple(list(range(N//2))+list(range(K,K+N//2))) and ke[N//2-1]<ke[N//2]
 ch=[act(ref,p)[1]for p in g];assert ch==[1,1,1,1,1,-1]and all(act(ref,p)[0]==ref for p in g)
 # generated exact finite group and character composition
 identity=tuple(range(2*K));G={identity:1};todo=deque([identity])
 while todo:
  p=todo.popleft()
  for q,s in zip(g,ch):
   r=tuple(q[x]for x in p);z=s*G[p]
   if r in G:assert G[r]==z
   else:G[r]=z;todo.append(r)
 assert len(G)==96 and all(act(ref,p)==(ref,z)for p,z in G.items())
 def orbit(rep):
  D={rep:1};todo=deque([rep])
  while todo:
   r=todo.popleft()
   for p,z in zip(g,ch):
    q,s=act(r,p);v=s*z*D[r]
    if q in D:assert D[q]==v
    else:D[q]=v;todo.append(q)
  assert 96%len(D)==0 and all(D[act(rep,p)[0]]==z*act(rep,p)[1]for p,z in G.items())
  return D
 oldset=set(old);seen=set();orbs=[]
 for d in old:
  if d in seen:continue
  o=orbit(d);assert not set(o)&seen;seen|=set(o);orbs.append((d,o))
 assert len(orbs)=={54:192,66:188}[N] and len(seen)=={54:12123,66:12157}[N]
 inc=sorted((len(o),len(oldset&set(o)))for r,o in orbs if len(oldset&set(o))!=len(o))
 assert inc==([(24,12),(48,10),(48,24),(96,48)]if N==54 else[(24,6),(48,12),(48,24),(48,24),(48,30),(96,60)])
 oldO=len(orbs)
 if N==54:
  for r in REPS:
   d=tuple(r);o=orbit(d);assert len(o)==96 and not set(o)&seen
   seen|=set(o);orbs.append((d,o))
 assert len(orbs)=={54:200,66:188}[N] and len(seen)=={54:12891,66:12157}[N]
 def guard(B):
  if set(B)!=seen:raise ValueError('incomplete support')
  for r,o in orbs:
   if any(B[e]!=s*B[r]for e,s in o.items()):raise ValueError('invalid equivariance')
  for p,c in zip(g,ch):
   for r,z in B.items():
    e,s=act(r,p)
    if B.get(e,None)!=s*c*z:raise ValueError('bad generator')
 def reject(B):
  try:guard(B)
  except ValueError:return
  raise RuntimeError('asymmetry accepted')
 states={}
 for tag in tags:
  raw=read(P/('coefficients'+tag+'.txt'),{(54,'1'):'b704d1ca6030bcbe562cbcd4cbfbb0b8c0ad1ff45ea516332b15f71123a73ed1',(54,'05'):'bee5b291ff8f33029c0bec3dfe050b49509aa8f2515d958adefe42ee17116a92',(66,'1'):'1d6500d8d54d405a0dc65d2551370df6d25c067fe83358c5ed43371c11e68263'}[N,tag])
  c=list(map(int,raw.split()));assert len(c)==len(old)
  D=dict(zip(old,c));B={}
  for j,(r,o)in enumerate(orbs):
   a=nearest(sum(s*D.get(e,0)for e,s in o.items()),len(o))if j<oldO else AMPS[tag][j-oldO]
   for e,s in o.items():B[e]=a*s
  guard(B)
  r,o=next((r,o)for r,o in orbs if len(o)>1);e=next(x for x in o if x!=r)
  C=B.copy();C[e]+=1;reject(C)
  C=B.copy();del C[e];reject(C)
  reject(D);reject({x:B[x]for x in old})
  states[tag]=B
  print(N,tag,'independent signed BFS, same-state coefficient guard and 4 negatives PASS',flush=True)
 close=monotonic()-begin
 begin=monotonic();bs={bit(d):d for d in seen};assert len(bs)==len(seen)
 M={tag:{bit(d):v for d,v in B.items()}for tag,B in states.items()}
 acc={tag:[0,0,Counter()]for tag in tags};weighted=checked=0
 def pair(x):
  a=x&-x;b=x^a;assert b and not b&(b-1);return a.bit_length()-1,b.bit_length()-1
 def diff(a,b):return sum((x-y)**2 for x,y in zip(k[a%K],k[b%K]))
 for d,o in orbs:
  x=bit(d);m=len(o);c={tag:M[tag][x]for tag in tags};v=sum(ke[j%K]for j in d)
  for tag,z in c.items():
   a=m*z*z;acc[tag][0]+=a;acc[tag][1]+=a*v
  for i,j in combinations(d,2):
   if i//K==j//K:
    w=diff(i,j)
    for tag,z in c.items():acc[tag][2][w]-=m*z*z
  for y,target in bs.items():
   checked+=1
   if (x^y).bit_count()!=4:continue
   i,j=pair(x&~y);a,b=pair(y&~x)
   p=diff(a,i)if a//K==i//K and b//K==j//K else 0
   q=diff(a,j)if a//K==j//K and b//K==i//K else 0
   if p==q:continue
   z=list(d);par=0
   for t in (i,j):
    u=bisect.bisect_left(z,t);assert z[u]==t;par^=u&1;z.pop(u)
   for t in (b,a):
    u=bisect.bisect_left(z,t);assert u==len(z)or z[u]!=t;par^=u&1;z.insert(u,t)
   assert tuple(z)==target;s=-1 if par else 1
   weighted+=m
   for tag,z in c.items():
    v=m*s*z*M[tag][y]
    if p:acc[tag][2][p]+=v
    if q:acc[tag][2][q]-=v
 assert weighted=={54:878158,66:795624}[N] and checked=={54:2578200,66:2285516}[N]
 for tag in tags:
  Z,T,V=acc[tag];B=states[tag]
  assert Z==sum(z*z for z in B.values()) and T==sum(z*z*sum(ke[i%K]for i in d)for d,z in B.items())
  st=f'{len(B)} {Z} {T}\n'+''.join(f'{j} {V[j]}\n' for j in sorted(V)if V[j])
  assert st==LOG[str(N)+'_'+tag]
 print('same audited exact shell streams PASS',N,tags,'orbits',len(orbs),'support',len(seen),'candidates',checked,'weighted',weighted,'closure incl shared guards seconds',close,'row for all tags seconds',monotonic()-begin,flush=True)
