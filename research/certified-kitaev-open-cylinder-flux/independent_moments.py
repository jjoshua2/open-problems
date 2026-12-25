# Alternative geometry, tree gauge enumeration and exact directed nuclear upper for every vortex class.
import numpy as np
from itertools import product
from collections import deque,Counter,defaultdict
from fractions import Fraction as F
from math import isqrt
import sympy as sp
from math import comb
def opengeom(L,M,cyl):
 cells=list(product(range(L),range(M)));N=len(cells);idx={p:i for i,p in enumerate(cells)}
 def key(x,y):return (x,y%M) if cyl else (x,y)
 E=[]
 for c,(dx,dy)in enumerate(((1,0),(0,1),(0,0))):
  for x,y in reversed(cells):
   z=key(x-dx,y-dy)
   if z in idx:E.append((idx[x,y],idx[z],c))
 assert len({(a,b)for a,b,c in E})==len(E)
 adj=[[]for _ in range(2*N)]
 for i,(a,b,c)in enumerate(E):adj[a].append((N+b,i));adj[N+b].append((a,i))
 seen={0};q=deque([0]);tree=set()
 while q:
  i=q.popleft()
  for j,k in adj[i]:
   if j not in seen:seen.add(j);q.append(j);tree.add(k)
 assert len(seen)==2*N and len(tree)==2*N-1
 ch=[i for i in range(len(E))if i not in tree];pos={k:i for i,k in enumerate(ch)}
 ei={(a,b):j for j,(a,b,c)in enumerate(E)};faces=[]
 for x,y in cells:
  AA=[key(x,y),key(x-1,y+1),key(x,y+1)]
  BB=[key(x-1,y),key(x-1,y+1),key(x,y)]
  if not all(z in idx for z in AA+BB):continue
  A=[idx[z]for z in AA];B=[idx[z]for z in BB]
  edges=[ei[A[i],B[i]]for i in range(3)]+[ei[A[(i+1)%3],B[i]]for i in range(3)]
  assert len(set(edges))==6
  faces.append(edges)
 fp=[sum(1<<pos[j]for j in face if j in pos)for face in faces]
 piv={}
 for x in fp:
  while x:
   k=x.bit_length()-1
   if k in piv:x^=piv[k]
   else:piv[k]=x;break
 assert len(piv)==len(faces) and len(ch)==len(faces)+int(cyl)
 assert 3*2*N-2*len(E)>0 and (3*2*N-2*len(E))%2==0
 return N,E,ch,faces,fp,adj
# Independent meet-in-the-middle exact moments in physical flux coordinates.
from math import comb
def coords(L,M,cyl):
 N,E,ch,faces,fp,adj=opengeom(L,M,cyl);pos={i:k for k,i in enumerate(ch)}
 # Exact author winding coordinate: first independent chord basis bit after physical faces.
 if cyl:
  ae=sorted(range(len(E)),key=lambda i:(E[i][0],(E[i][2]+1)%3))
  pa=list(range(2*N));at=[];ac=[]
  def root(i):
   while pa[i]!=i:i=pa[i]
   return i
  for j in ae:
   a,b,c=E[j];x,y=root(a),root(N+b)
   if x!=y:pa[x]=y;at.append(j)
   else:ac.append(j)
  apos={j:i for i,j in enumerate(ac)}
  ap=[sum(1<<apos[j]for j in f if j in apos)for f in faces]
  basis={}
  def add(x):
   while x:
    k=x.bit_length()-1
    if k in basis:x^=basis[k]
    else:basis[k]=x;return True
   return False
  for x in ap:assert add(x)
  j=next(j for j in range(len(ac))if add(1<<j))
  chord=ac[j];a,b,c=E[chord];dest=N+b
  T=[[]for _ in range(2*N)]
  for h in at:
   x,y,c=E[h];T[x].append((N+y,h));T[N+y].append((x,h))
  seen={a:[]};q=deque([a])
  while dest not in seen:
   v=q.popleft()
   for u,h in T[v]:
    if u not in seen:seen[u]=seen[v]+[h];q.append(u)
  cycle=seen[dest]+[chord]
  fp.append(sum(1<<pos[i]for i in cycle if i in pos))
 # GF2 elimination convert independent chord bits to physical face bits and author extra winding.
 basis={}
 for j,x in enumerate(fp):
  z=1<<j
  while x:
   k=x.bit_length()-1
   if k in basis:x^=basis[k][0];z^=basis[k][1]
   else:basis[k]=(x,z);break
  assert x
 assert len(basis)==len(ch)
 def convert(x):
  z=0
  while x:
   k=x.bit_length()-1;x^=basis[k][0];z^=basis[k][1]
  return z
 ew={i:convert(1<<pos[i])if i in pos else 0 for i in range(len(E))}
 byB=defaultdict(list)
 for i,(a,b,c)in enumerate(E):byB[b].append((a,ew[i]))
 M=[defaultdict(int)for _ in range(N)]
 for z in byB.values():
  for(a,x)in z:
   for(b,y)in z:M[a][b,x^y]+=1
 return N,E,M,len(faces),len(ch)
def moments(L,M,cyl,K):
 N,E,adj,nf,nc=coords(L,M,cyl);mom=[Counter()for _ in range(K+1)]
 # Tr M^k=Σ_{i,j} (M^floor(k/2))_ij (M^ceil(k/2))_ji.
 # M symmetric even as Walsh polynomial. Build paths only half length.
 for root in range(N):
  layer=[{root:{0:1}}]
  for t in range(1,(K+1)//2+1):
   z={}
   for a,m in layer[-1].items():
    for (b,f),v in adj[a].items():
     q=z.setdefault(b,defaultdict(int))
     for g,c in m.items():q[f^g]+=c*v
   layer.append(z)
  for k in range(K+1):
   a,b=layer[k//2],layer[(k+1)//2]
   for j,x in a.items():
    if j not in b:continue
    for f,v in x.items():
     for h,c in b[j].items():mom[k][f^h]+=v*c
 # Literal allplus moment check with independent direct matrix.
 B=np.zeros((N,N),dtype=object)
 for a,b,c in E:B[a,b]=1
 X=B@B.T;Y=np.eye(N,dtype=object)
 for m in mom:assert sum(m.values())==int(np.trace(Y));Y=Y@X
 return N,mom,nf,nc,B
# exact Hermite interpolation using independent Lagrange formula.
def add(a,b):
 n=max(len(a),len(b));return [(a[i]if i<len(a)else 0)+(b[i]if i<len(b)else 0)for i in range(n)]
def mul(a,b):
 c=[F(0)]*(len(a)+len(b)-1)
 for i,x in enumerate(a):
  for j,y in enumerate(b):c[i+j]+=x*y
 return c
def hermite(nodes):
 X=[s*s for s in nodes];p=[F(0)]
 for i,x in enumerate(X):
  L=[F(1)]
  for j,y in enumerate(X):
   if i!=j:L=mul(L,[-y/(x-y),1/(x-y)])
  d=sum(j*c*x**(j-1)for j,c in enumerate(L)if j)
  H=[nodes[i]+2*nodes[i]*d*x-x/(2*nodes[i]),-2*nodes[i]*d+1/(2*nodes[i])]
  p=add(p,mul(mul(L,L),H))
 for x,s in zip(X,nodes):
  assert sum(c*x**i for i,c in enumerate(p))==s and sum(i*c*x**(i-1)for i,c in enumerate(p)if i)==1/(2*s)
 return p
def trial(B):
 n=len(B);Q=1<<34
 u,s,v=np.linalg.svd(B.astype(float));U=np.vectorize(int,otypes=[object])(np.rint(u*Q));V=np.vectorize(int,otypes=[object])(np.rint(v*Q))
 I=np.eye(n,dtype=object);du=max(sum(abs(int(x))for x in r)for r in U.T@U-Q*Q*I)
 dv=max(sum(abs(int(x))for x in r)for r in V@V.T-Q*Q*I)
 num=sum(int(x)for x in (B*(U@V)).ravel());assert num>0
 return F(num,Q*Q+du+dv)
import json
expected=json.loads("[\n  {\n    \"L\": 7,\n    \"M\": 7,\n    \"cylinder\": false,\n    \"raw_lower\": \"-15098038674370616097091004009972512707340627475882957645683546909111042119248634444971034014856339604998627107098760581804631755834578635986525021/207553630765369334241465730051430620073314371173805052185755811791447871769543319443688299810258031775473479916014399894595432225460705922944000\",\n    \"raw_upper\": \"-5436267593914483234147636/75557863734973567523859\",\n    \"vortex_count_max\": 18,\n    \"plaquettes\": 36,\n    \"proofs\": [\n      {\n        \"nodes\": [\n          \"1257/2000\",\n          \"1919/1250\",\n          \"4659/2000\",\n          \"1393/500\"\n        ],\n        \"degree\": 7,\n        \"lower\": \"-257098423480801527070462670374526035829564697742084222697054419714686805717685395913/3525602351587229419333034828680011489810910735696706583480295986570477020228510700\",\n        \"physical_trial_upper\": \"-5436267593914483234147636/75557863734973567523859\",\n        \"cap\": 18,\n        \"plaquettes\": 36,\n        \"excluded_gap\": \"42206946190946416810706937010761840025257549345793228242493930128984794765156542134527785340923019818531/1864708874454511757224753460640145950366874495004546264921811755798855604839762054896360999315880007539100\",\n        \"moment_counts\": [\n          1,\n          1,\n          1,\n          37,\n          37,\n          122,\n          172,\n          496\n        ],\n        \"coefficient_count\": 496,\n        \"delta_min\": \"373278329445280426513882028703037829283174416236652092220017387156250000000000/7330460334983348297623141722998043691686052024715924579513486704750496774732547\",\n        \"delta_max\": \"58482974515980958257471193834817991556692213200249052121673756102781250000000000/740376493833318178059937314022802412860291254496308382530862157179800174247987247\"\n      },\n      {\n        \"nodes\": [\n          \"6507/10000\",\n          \"3261/2500\",\n          \"10147/5000\",\n          \"6473/2500\",\n          \"7301/2500\"\n        ],\n        \"degree\": 9,\n        \"lower\": \"-15098038674370616097091004009972512707340627475882957645683546909111042119248634444971034014856339604998627107098760581804631755834578635986525021/207553630765369334241465730051430620073314371173805052185755811791447871769543319443688299810258031775473479916014399894595432225460705922944000\",\n        \"physical_trial_upper\": \"-5436267593914483234147636/75557863734973567523859\",\n        \"cap\": 22,\n        \"plaquettes\": 36,\n        \"excluded_gap\": \"1284130444122435710396843033139273475708344381611893260410922549003011302164735129083112729387491621436174925457248976560527367036134558805492618941691363557853342919/77249892240449984063102349556683427107276199540486767867542024055943941653905524575624515676205196957943174991716766211281554485883565853446662625532416140356454784000\",\n        \"moment_counts\": [\n          1,\n          1,\n          1,\n          37,\n          37,\n          122,\n          172,\n          496,\n          896,\n          2443\n        ],\n        \"coefficient_count\": 2443,\n        \"delta_min\": \"9481026317745774255795099467528326056681123000524827602979820465002952570873856584926680852489682123427274124956425625802612304687500000/340696989679528552701853057079880929968291017058107128020160976602766673397379313364071680918793422024807129107794174392540389094419849523\",\n        \"delta_max\": \"2084899208756710414587686863390531732585858255023018339032432595306865003426829275925797439133655472879422513929259759328298950195312500000/30808742066734510551467569304509232667132601971111687433823128312793043465791586479922482003085176591671844675033387484354009470966823535437\"\n      }\n    ]\n  },\n  {\n    \"L\": 11,\n    \"M\": 11,\n    \"cylinder\": false,\n    \"raw_lower\": \"-15217173849429433861767959462281753395091225185417519078746758771996465040361416241700307266448021716388476040221383908853061546155119513470473295691/82813898675382364362344826290520817409252434098348215822116568904787700836047784458031631624292954678413918486489745557943577457958821663254656000\",\n    \"raw_upper\": \"-13769219152616514615273487/75557863745748087170499\",\n    \"vortex_count_max\": 38,\n    \"plaquettes\": 100,\n    \"proofs\": [\n      {\n        \"nodes\": [\n          \"6711/10000\",\n          \"1969/1250\",\n          \"4671/2000\",\n          \"5603/2000\"\n        ],\n        \"degree\": 7,\n        \"lower\": \"-337792210231002914870678247012543875023650324777786260721621783274532020213952706373724903/1833854067582555734622244504364803106073058357139742203566283445726572539945583275441500\",\n        \"physical_trial_upper\": \"-13769219152616514615273487/75557863745748087170499\",\n        \"cap\": 38,\n        \"plaquettes\": 100,\n        \"excluded_gap\": \"2231928490387888551143913712365720992334300886660318729915454021769377268780621622620297627162313955283037/52906489411221325099649425485863066851590585557505013413919539071426371419999223568149990363640591176021500\",\n        \"moment_counts\": [\n          1,\n          1,\n          1,\n          101,\n          101,\n          362,\n          524,\n          1648\n        ],\n        \"coefficient_count\": 1648,\n        \"delta_min\": \"81041083828659626751107735307535293715777666805244119006980427151500000000000000/1576153044763692079606570265891536833754240100678764248875189897487385079454734229\",\n        \"delta_max\": \"872574119361584135548440327283380383544105108195301214794350361944621500000000000000/11003124405495334407733467026188818636438350142838453221397700674359435239673499652649\"\n      },\n      {\n        \"nodes\": [\n          \"6507/10000\",\n          \"3261/2500\",\n          \"10147/5000\",\n          \"6473/2500\",\n          \"7301/2500\"\n        ],\n        \"degree\": 9,\n        \"lower\": \"-15217173849429433861767959462281753395091225185417519078746758771996465040361416241700307266448021716388476040221383908853061546155119513470473295691/82813898675382364362344826290520817409252434098348215822116568904787700836047784458031631624292954678413918486489745557943577457958821663254656000\",\n        \"physical_trial_upper\": \"-13769219152616514615273487/75557863745748087170499\",\n        \"cap\": 51,\n        \"plaquettes\": 100,\n        \"excluded_gap\": \"4420600566319806184392750377430634867291521088814961583934034648729821513159722370618963780851909005250073725495611298122498974229261029336292559040582665047720893/377237672416273508615424842987135521937357370371575974786205983835464227712018440998481785551668584618792834726627113459969685312565658525746887641584797769718912000\",\n        \"moment_counts\": [\n          1,\n          1,\n          1,\n          101,\n          101,\n          362,\n          524,\n          1648,\n          3120,\n          9275\n        ],\n        \"coefficient_count\": 9275,\n        \"delta_min\": \"9481026317745774255795099467528326056681123000524827602979820465002952570873856584926680852489682123427274124956425625802612304687500000/340696989679528552701853057079880929968291017058107128020160976602766673397379313364071680918793422024807129107794174392540389094419849523\",\n        \"delta_max\": \"2084899208756710414587686863390531732585858255023018339032432595306865003426829275925797439133655472879422513929259759328298950195312500000/30808742066734510551467569304509232667132601971111687433823128312793043465791586479922482003085176591671844675033387484354009470966823535437\"\n      }\n    ]\n  },\n  {\n    \"L\": 6,\n    \"M\": 6,\n    \"cylinder\": true,\n    \"raw_lower\": \"-106875820152157229242865307939060069724898387651372972797500400931777503498401594157522163/1942368094796485501744780631482365635473383733878712325485022058803520375272440234527165\",\n    \"raw_upper\": \"-411562531384626961264357/7555786373179722549460\",\n    \"vortex_count_max\": 12,\n    \"plaquettes\": 30,\n    \"proofs\": [\n      {\n        \"nodes\": [\n          \"57/80\",\n          \"1579/1000\",\n          \"1483/625\",\n          \"7101/2500\"\n        ],\n        \"degree\": 7,\n        \"lower\": \"-106875820152157229242865307939060069724898387651372972797500400931777503498401594157522163/1942368094796485501744780631482365635473383733878712325485022058803520375272440234527165\",\n        \"physical_trial_upper\": \"-411562531384626961264357/7555786373179722549460\",\n        \"cap\": 12,\n        \"plaquettes\": 30,\n        \"excluded_gap\": \"21793065082496914322615322245691832427016026652604081852716360370006583023461813759434076075514220437889111/1761134205883481365003424226414035077398206125401576307477493596928416491763662816667715556761669689371129708\",\n        \"moment_counts\": [\n          1,\n          1,\n          1,\n          31,\n          31,\n          109,\n          163,\n          643\n        ],\n        \"coefficient_count\": 643,\n        \"delta_min\": \"49924442580227170819749126816286709850678968757915493146945523710647504606875000000000/1165420856877891301046868378889419381284030240327227395291013235282112225163464140716299\",\n        \"delta_max\": \"21500204416106089824863620597029912953922457939611771642555220671257501535625000000000/388473618959297100348956126296473127094676746775742465097004411760704075054488046905433\"\n      }\n    ]\n  }\n]\n")
# expected format inspect if wrapped
if isinstance(expected,dict):print('expected keys',expected.keys());expected=expected.get('cases',expected.get('results',expected))
for r in expected:
 l,m,cyl=r['L'],r['M'],r['cylinder'];K=max(x['degree']for x in r['proofs'])
 N,mom,nf,nc,B=moments(l,m,cyl,K);assert nf==r['plaquettes']
 tr=trial(B);tr0=-F(r['raw_upper']);assert abs(tr-tr0)<F(1,10**6)
 print('trial',l,m,cyl,'independent trace LB',float(tr),'author',float(tr0),'difference',float(tr-tr0),flush=True)
 for row in r['proofs']:
  p=hermite(list(map(F,row['nodes'])));A=defaultdict(F)
  for j,c in enumerate(p):
   for a,b in mom[j].items():A[a]+=c*b
  assert [len(x)for x in mom[:len(p)]]==row['moment_counts'] and len(A)==row['coefficient_count']
  plus=sum(A.values())
  # Derive negative-product penalties via exact per-bit support.
  delta=[2*A.get(1<<j,F(0)) for j in range(nc)]
  for a,c in A.items():
   if c<0 and a.bit_count()>1:
    while a:
     x=a&-a;a^=x;delta[x.bit_length()-1]+=2*c
  assert min(delta[:nf])==F(row['delta_min']) and max(delta[:nf])==F(row['delta_max'])
  C=plus-(min(0,delta[-1])if cyl else 0)
  pre=[F(0)]
  for d in sorted(delta[:nf]):pre.append(pre[-1]+d)
  lo=-C+min(pre);assert lo==F(row['lower'])
  feasible=[i for i,v in enumerate(pre)if C-v>=tr0];cap=max(feasible)
  gap=min(tr0-C+pre[i]for i in range(cap+1,nf+1))
  assert cap==row['cap'] and gap==F(row['excluded_gap'])
  # independent physical trial also supports same cap.
  assert all(C-pre[i]<tr for i in range(cap+1,nf+1))
  print('exact MITM',l,m,cyl,'degree',len(p)-1,'moments',row['moment_counts'],'poly terms',len(A),'lower',float(lo),'cap',cap,'gap',float(gap),'PASS',flush=True)
