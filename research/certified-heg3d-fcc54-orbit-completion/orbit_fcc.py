from fractions import Fraction as F
from itertools import permutations,product,combinations
from collections import Counter
from pathlib import Path
from time import monotonic
from hashlib import sha256
import gzip,json,sys
N=54;K=137;C=24
k=sorted([(x,y,z)for x,y,z in product(range(-4,5),repeat=3)if x*x+y*y+z*z<=C and (x-y)%2==0 and(x-z)%2==0],key=lambda q:(sum(a*a for a in q),*q));idx={q:i for i,q in enumerate(k)}
assert len(k)==K
P=Path(sys.argv[1]);
for name,hh in [('det_basis.txt.gz','53e3932d27295f3efe4e71fc91d8dcb44af28b91b0326550d414354710f45fc0'),('coefficients.json.gz','8883d3007361bb23153df6235e4b0a2d96bcf3c484c4fd401d50e4839224501b')]:
 assert sha256((P/name).read_bytes()).hexdigest()==hh
old=[tuple(map(int,l.split()))for l in gzip.decompress((P/'det_basis.txt.gz').read_bytes()).decode().splitlines()]
c=json.loads(gzip.decompress((P/'coefficients.json.gz').read_bytes()))['coeffs']
assert len(old)==len(c)==8001;D=dict(zip(old,c));assert len(D)==8001;ref=old[0];assert ref==tuple(range(27))+tuple(range(K,K+27));assert all(tuple(sorted(set(d)))==d and min(d)>=0 and max(d)<2*K for d in old)
t0=monotonic()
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
print('orbits',len(O),Counter(len(o)for r,o in O),'missing',len(se-set(D)),'mismatch',sum(B[d]!=D[d]for d in D),'closure',monotonic()-t0,flush=True)
assert all(sum(k[i%K][j]for i in d)==0 for d in B for j in range(3))
assert all(len(d)==54 and sum(i<K for i in d)==27 for d in B)
def check_character(B):
 seen=set()
 for r,o in O:
  assert not seen&set(o) and r in B and all(e in B and B[e]==s*B[r] for e,s in o.items())
  seen.update(o)
 assert seen==set(B)
check_character(B)
r,o=next((r,o)for r,o in O if len(o)>1)
e=next(e for e in o if e!=r)
def reject(z):
 try:check_character(z)
 except AssertionError:return
 raise AssertionError('invalid character passed')
z=B.copy();z[e]+=1;reject(z)
z=B.copy();del z[e];reject(z)
reject(D)
print('actual old and deliberate asymmetric/missing image REJECT',flush=True)
mode=sys.argv[2] if len(sys.argv)>2 else 'complete'
if mode=='old': B=D;O=[(d,{d:1})for d in B]
elif mode=='truncated':B={d:B[d]for d in D};O=[(d,{d:1})for d in B]
elif mode=='full': O=[(d,{d:1})for d in B]
else:assert mode=='complete'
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
EXPECTED=json.loads("{\"old\":\"8001 999999999999522546641605 291353832662583534436995242\\n3 -138312687931834306404354307\\n4 -99768854590938973054862828\\n8 -133029263918089119234527671\\n11 -149019635185108157527043402\\n12 -55903528441996767659503585\\n16 -29857139926322638198516216\\n19 -45654111130803647523532027\\n20 -46063124990769953983269967\\n24 -47176716534777713415314085\\n27 4498711596858761399552288\\n32 -11998988095065373791357894\\n35 2651920980579599169128890\\n36 1342661452927888080867617\\n40 278666932394431840957475\\n43 282384433916376360137193\\n44 236416408146092844548146\\n48 -20505621330475785159105\\n51 131028709539699505771512\\n52 125991379168349650398167\\n56 -44241878176139814054495\\n59 -24760222101223177360057\\n64 -626095490185724689576\\n67 -2082857087959920420114\\n68 -2632730078686912733398\\n72 -1903426211107196294464\\n75 -2109950305301835925806\\n76 -673182261802357257675\\n80 -413325127246455087538\\n\",\"truncated\":\"8001 998645011073061338953299 290944627937976794669222586\\n3 -138161698762300658084673026\\n4 -99658486746610078628382512\\n8 -132870791242928437088985910\\n11 -148361923457681267579695118\\n12 -55830197172915784527867290\\n16 -29816704599091201065274900\\n19 -45584769497809864802030080\\n20 -45998850717834625310202296\\n24 -47118229213221128473552890\\n27 4505215799037645539639934\\n32 -11983022109911261094464070\\n35 2658974144408455813888112\\n36 1342434928497017800922524\\n40 278637484382500562142224\\n43 284616354840230366836580\\n44 236416458503382836974992\\n48 -20505580299073637690328\\n51 132144649638032969743834\\n52 125991383619296957252880\\n56 -44241796171949169772800\\n59 -24760222038099224764608\\n64 -626095489839670030872\\n67 -2082857087505934354176\\n68 -2632730074205501380224\\n72 -1903426208725364750328\\n75 -2109950304965556612672\\n76 -673182259522217803104\\n80 -413325127264189525656\\n\",\"full\":\"8165 999122007923839719401136 291088680986911865564469360\\n3 -138214728225258201968154544\\n4 -99697997229825573950253840\\n8 -132929754685314309168788064\\n11 -148895021763029329862553648\\n12 -55856094224341000557759096\\n16 -29833081754942358746895960\\n19 -45608130611301354130294416\\n20 -46020973358859507552744912\\n24 -47137397322462360408818784\\n27 4504979688992740233582272\\n32 -11988531884607780967895808\\n35 2656940876777844142684128\\n36 1343407843611950277619944\\n40 278906135511018548800800\\n43 283893412995558471908880\\n44 236416458503382836974992\\n48 -20505580299073637690328\\n51 131783178715697022279984\\n52 125991383619296957252880\\n56 -44241796171949169772800\\n59 -24760222038099224764608\\n64 -626095489839670030872\\n67 -2082857087505934354176\\n68 -2632730074205501380224\\n72 -1903426208725364750328\\n75 -2109950304965556612672\\n76 -673182259522217803104\\n80 -413325127264189525656\\n\",\"complete\":\"8165 999122007923839719401136 291088680986911865564469360\\n3 -138214728225258201968154544\\n4 -99697997229825573950253840\\n8 -132929754685314309168788064\\n11 -148895021763029329862553648\\n12 -55856094224341000557759096\\n16 -29833081754942358746895960\\n19 -45608130611301354130294416\\n20 -46020973358859507552744912\\n24 -47137397322462360408818784\\n27 4504979688992740233582272\\n32 -11988531884607780967895808\\n35 2656940876777844142684128\\n36 1343407843611950277619944\\n40 278906135511018548800800\\n43 283893412995558471908880\\n44 236416458503382836974992\\n48 -20505580299073637690328\\n51 131783178715697022279984\\n52 125991383619296957252880\\n56 -44241796171949169772800\\n59 -24760222038099224764608\\n64 -626095489839670030872\\n67 -2082857087505934354176\\n68 -2632730074205501380224\\n72 -1903426208725364750328\\n75 -2109950304965556612672\\n76 -673182259522217803104\\n80 -413325127264189525656\\n\"}")
assert output==EXPECTED[mode]
print(output,end='');print('checked',checked,'weighted',weighted,'time',monotonic()-t,flush=True)