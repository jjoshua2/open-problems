from fractions import Fraction as F
from itertools import permutations,product,combinations
from pathlib import Path
from collections import Counter
from hashlib import sha256
from time import monotonic
import json,sys
N=int(sys.argv[1]);tag=sys.argv[2];assert (N,tag)in [(54,'1'),(54,'05'),(66,'1')]
t0=monotonic();K=251;C=14
k=sorted([(x,y,z)for x,y,z in product(range(-3,4),repeat=3)if x*x+y*y+z*z<=C],key=lambda q:(sum(a*a for a in q),*q));idx={q:i for i,q in enumerate(k)}
P=Path('qmbl_sc_cid38_54/n54_c14_12k'if N==54 else 'qmbl_sc_cid66_114/n66_c14_12k')
def read(name,sha):
 z=(P/name).read_bytes();assert sha256(z).hexdigest()==sha;return z.decode()
old=[tuple(map(int,l.split()))for l in read('det_basis.txt',{54:'4db1d76ad183fc16bb4f8495fd12b8a98e70da3812c3d3955380220bd9883e94',66:'034f4de9649b5ee8a0f32dc142270bdb4764051b752bf42a44cfe7819c574264'}[N]).splitlines()]
c=list(map(int,read('coefficients'+tag+'.txt',{(54,'1'):'b704d1ca6030bcbe562cbcd4cbfbb0b8c0ad1ff45ea516332b15f71123a73ed1',(54,'05'):'bee5b291ff8f33029c0bec3dfe050b49509aa8f2515d958adefe42ee17116a92',(66,'1'):'1d6500d8d54d405a0dc65d2551370df6d25c067fe83358c5ed43371c11e68263'}[N,tag]).split()))
assert len(old)==len(c)==12001;D=dict(zip(old,c));ref=old[0]
G=[]
for perm in permutations(range(3)):
 for signs in product((-1,1),repeat=3):
  p=[idx[tuple(s*q[j]for s,j in zip(signs,perm))]for q in k]
  for swap in (0,1):G.append([p[i%K]+K*((i//K)^swap)for i in range(2*K)])
assert len({tuple(p)for p in G})==96
def act(o,p):
 a=[p[i]for i in o];mask=par=0
 for x in a:assert not (mask>>x)&1;par^=(mask>>(x+1)).bit_count()&1;mask|=1<<x
 return tuple(sorted(a)),(-1)**par
chi=[]
for p in G:
 a,s=act(ref,p);assert a==ref;chi.append(s)
def orbit(r):
 d={}
 for p,c in zip(G,chi):
  a,s=act(r,p);z=c*s
  if a in d:assert d[a]==z
  d[a]=z
 return d
se=set();O=[];B={}
for d in old:
 if d in se:continue
 o=orbit(d);assert not se&set(o);se.update(o)
 a=round(F(sum(s*D.get(e,0)for e,s in o.items()),len(o)))
 for e,s in o.items():B[e]=s*a
 O.append((d,o))
assert len(O)=={54:192,66:188}[N] and len(se)=={54:12123,66:12157}[N]
if N==54:
 reps=json.loads("[[0,2,3,4,5,6,7,8,9,10,12,13,14,15,16,17,18,19,20,21,22,23,24,25,26,49,59,251,252,253,254,255,256,257,258,259,260,261,262,263,264,265,266,267,268,269,270,271,272,273,274,275,276,277],[0,2,3,4,5,6,7,8,9,10,11,12,13,14,15,16,17,18,19,20,21,22,23,24,25,26,62,251,252,253,254,255,256,257,258,259,260,261,262,263,264,265,266,267,268,269,271,272,273,274,275,276,277,316],[0,2,3,4,5,6,7,8,9,10,11,12,13,14,15,16,17,18,19,20,21,22,23,24,25,26,63,251,252,253,254,255,256,257,259,260,261,262,263,264,265,266,267,268,269,270,271,272,273,274,275,276,277,290],[0,2,3,4,5,6,7,8,9,10,11,12,13,14,15,16,17,18,19,20,21,22,23,24,25,26,62,251,252,253,254,255,256,257,258,259,260,261,263,264,265,266,267,268,269,270,271,272,273,274,275,276,277,296],[0,2,3,4,5,6,7,8,9,10,11,12,13,14,15,16,17,18,19,20,21,22,23,24,25,26,63,251,252,253,254,255,256,257,258,259,260,261,262,263,264,265,267,268,269,270,271,272,273,274,275,276,277,302],[0,1,3,4,5,6,7,8,9,10,11,12,13,14,15,16,17,18,19,20,21,22,23,24,25,26,63,251,252,253,254,255,256,257,258,259,260,261,262,263,264,265,266,267,268,269,270,271,272,273,274,275,277,331],[1,2,3,4,5,6,7,8,9,10,11,12,13,14,15,16,17,18,19,20,21,22,23,24,25,26,35,251,252,253,254,255,256,257,258,259,260,261,262,263,264,265,266,267,268,269,271,272,273,274,275,276,277,322],[1,2,3,4,5,6,7,8,9,10,11,12,13,14,15,16,17,18,19,20,21,22,23,24,25,26,38,251,252,253,254,255,256,257,259,260,261,262,263,264,265,266,267,268,269,270,271,272,273,274,275,276,277,295]]")
 amp={'1':[139782948,166014280,157306808,167146835,154133918,-166762523,-170212103,-156517664],'05':[95491228,104062884,100447807,104572281,99114148,-104333398,-105949299,-100185747]}[tag]
 for r,z in zip(reps,amp):
  r=tuple(r);o=orbit(r);assert len(o)==96 and not se&set(o);O.append((r,o));se.update(o)
  for e,s in o.items():B[e]=s*z
assert len(B)=={54:12891,66:12157}[N] and len(O)=={54:200,66:188}[N]
def check_character(B):
 allset=set()
 for r,o in O:
  assert r in B and not allset&set(o)and all(e in B and B[e]==s*B[r]for e,s in o.items())
  allset.update(o)
 assert set(B)==allset
 # Orbit maps complete because generated all G. Explicit independent generator probes all D.
 for perm,sg,swap in [((1,0,2),(1,1,1),0),((0,2,1),(1,1,1),0),((0,1,2),(-1,1,1),0),((0,1,2),(1,-1,1),0),((0,1,2),(1,1,-1),0),((0,1,2),(1,1,1),1)]:
  p0=[idx[tuple(s*q[j]for s,j in zip(sg,perm))]for q in k];p=[p0[i%K]+K*((i//K)^swap)for i in range(2*K)]
  c=act(ref,p)[1]
  for d,z in B.items():
   e,s=act(d,p);assert e in B and B[e]==c*s*z
check_character(B)
# Deliberate negative controls distinct from actual original state: one amplitude shift and one missing image.
r,o=next((r,o)for r,o in O if len(o)>1);a=next(e for e in o if e!=r)
def reject(x):
 try:check_character(x)
 except AssertionError:return
 raise AssertionError('invalid asymmetric vector passed')
b=B.copy();b[a]+=1;reject(b);b=B.copy();del b[a];reject(b)
print('GENERATOR + TWO ASYMMETRIC NEGATIVES PASS; closure_seconds',monotonic()-t0,flush=True)
t=monotonic()
def bit(o):return sum(1<<i for i in o)
bs=[(bit(o),z)for o,z in B.items()]
def occ(d):
 while d:
  x=d&-d;yield x.bit_length()-1;d-=x
def parity(d,i):return -1 if (d&((1<<i)-1)).bit_count()&1 else 1
def diff(a,b):return sum((u-v)**2 for u,v in zip(k[a%K],k[b%K]))
def terms(d,e):
 if (d^e).bit_count()!=4:return
 i,j=occ(d&~e);a,b=occ(e&~d)
 if i//K+j//K!=a//K+b//K:return
 if any(k[i%K][l]+k[j%K][l]!=k[a%K][l]+k[b%K][l]for l in range(3)):return
 p=diff(a,i)if a//K==i//K and b//K==j//K else 0;q=diff(a,j)if a//K==j//K and b//K==i//K else 0
 if p==q:return
 s=1;z=d
 for m in (i,j,b,a):s*=parity(z,m);z^=1<<m
 assert z==e
 return p,q,s
Z=T=0;V=Counter();weighted=checked=0
for r,o in O:
 m=len(o);z=B[r];d=bit(r);Z+=m*z*z;T+=m*z*z*sum(sum(v*v for v in k[i%K])for i in r)
 for i,j in combinations(r,2):
  if i//K==j//K:V[diff(i,j)]-=m*z*z
 for e,w in bs:
  checked+=1;x=terms(d,e)
  if x:
   p,q,s=x;v=m*z*w*s
   if p:V[p]+=v
   if q:V[q]-=v
   weighted+=m
assert Z==sum(z*z for z in B.values())and T==sum(z*z*sum(sum(v*v for v in k[i%K])for i in r)for r,z in B.items())
output='\n'.join([f'{len(B)} {Z} {T}']+[f'{m} {v}'for m,v in sorted(V.items())if v])+'\n'
LOG=json.loads("{\"54:1\":\"12891 10018657433626672087158 1092210470651501282881548\\n1 -1194709655122676491466436\\n2 -1742930142233992046940552\\n3 -815487650153229701610352\\n4 -558086305255785745267308\\n5 -1489385714244647557122192\\n6 -958152323610686083905024\\n8 -355162100647283604540888\\n9 -454297780036227534062844\\n10 52032079943446637751936\\n11 38763321122836565394192\\n12 -77915588760842629531056\\n13 23901507679974694934496\\n14 30595667673509659121184\\n16 -188747613532417356024\\n17 5541154045933861095456\\n18 1752715839896700946104\\n19 1970847467492724381072\\n20 -334731780415842618192\\n21 -473508684665682322272\\n22 652916277120778636464\\n24 -89528071674493015272\\n25 -89137869768679638384\\n26 -109225261360232016384\\n27 -23570265606016305136\\n29 -34844186556925694112\\n32 -5207938587539407368\\n33 -4855464873601901424\\n34 -2273297901438154800\\n36 -1136648950719077400\\n\",\"54:05\":\"12891 10007534299602282797374 1085654497259082358712796\\n1 -1170355880692772157060828\\n2 -1667729062519221319072272\\n3 -765070332537015347456896\\n4 -551876103198637721443188\\n5 -1472057658059898773375376\\n6 -956677539955027202381520\\n8 -356219657662541285651472\\n9 -459646308233284161601932\\n10 40501344438800472897888\\n11 30365485586809114250304\\n12 -78397291363661384596208\\n13 18043724651332095022032\\n14 23671472161071404570112\\n16 -100208075172035389200\\n17 4455545617778264539248\\n18 1358757392102217912552\\n19 1495416857307839906016\\n20 -163054367060188569936\\n21 -228243287691879205056\\n22 519741783948139300320\\n24 -42167411502361247256\\n25 -40607581747242743040\\n26 -49542206115246706272\\n27 -9803749390265902656\\n29 -15554009165015991552\\n32 -2177374956810417696\\n33 -2043513027116170176\\n34 -961754263889333808\\n36 -480877131944666904\\n\",\"66:1\":\"12157 9998052660460250368516 1570740237836010919556784\\n1 -1400653276885768759807632\\n2 -2260903245525170855545416\\n3 -1230331235092058377733152\\n4 -659331719131304147111760\\n5 -1921908490074832666522368\\n6 -1423001409776556785085888\\n8 -597218187983178733219560\\n9 -556284814407690001007904\\n10 -458793213120638084307504\\n11 -466905149608683886894080\\n12 -76367116198739969695448\\n13 32770545574384410348816\\n14 49767740685957439648896\\n16 -60035819147814303343080\\n17 20213409849431849061744\\n18 10265033373175524390312\\n19 1019657020442175273360\\n20 1137690206984770315608\\n21 2613350014991864623584\\n22 603814046174700845520\\n24 -190709638421296304208\\n25 280840843610016292128\\n26 600409108223690534832\\n27 -138987064906422535104\\n29 -74394369698253542304\\n30 -45386758113457030944\\n32 -2626777533059089680\\n33 -6522463861123662432\\n34 -4390505434616938080\\n35 -4355126568470066784\\n36 -3404951932258693656\\n37 -4607556583890168192\\n38 -2186141158879405248\\n40 -1093070579439702624\\n\"}")
assert output==LOG[f'{N}:{tag}']
print('EXACT STREAM MATCH',N,tag,'reps',len(O),'support',len(B),'ordered candidates',checked,'weighted nonzero directed',weighted,'row_seconds',monotonic()-t,flush=True)
print(output,end='')
