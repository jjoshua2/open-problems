import json
OLD=json.loads("[{\"T\":\"0\",\"b\":\"507/1000\",\"logZ_upper\":\"599704729914221/250000000000000\",\"mu_upper\":\"3983187/1953125\",\"triplet_lower\":\"78409365333/500000000000\",\"raw_lower\":\"78409365333/500000000000\",\"dimension_only\":\"78409365333/500000000000\",\"prior_pair\":\"962257753/31250000000\"},{\"T\":\"1/40\",\"b\":\"479/1000\",\"logZ_upper\":\"2456819324795601/1000000000000000\",\"mu_upper\":\"2126274362613/1000000000000\",\"triplet_lower\":\"135098076013/1000000000000\",\"raw_lower\":\"135098076013/1000000000000\",\"dimension_only\":\"129353423449/1000000000000\",\"prior_pair\":\"11985981267/500000000000\"},{\"T\":\"1/20\",\"b\":\"457/1000\",\"logZ_upper\":\"2504539672654611/1000000000000000\",\"mu_upper\":\"2215236890583/1000000000000\",\"triplet_lower\":\"5642872201/50000000000\",\"raw_lower\":\"5642872201/50000000000\",\"dimension_only\":\"101888116233/1000000000000\",\"prior_pair\":\"16988404089/1000000000000\"},{\"T\":\"3/40\",\"b\":\"109/250\",\"logZ_upper\":\"318998303142159/125000000000000\",\"mu_upper\":\"576550895763/250000000000\",\"triplet_lower\":\"90115770903/1000000000000\",\"raw_lower\":\"90115770903/1000000000000\",\"dimension_only\":\"9302851127/125000000000\",\"prior_pair\":\"984751873/100000000000\"},{\"T\":\"1/10\",\"b\":\"52/125\",\"logZ_upper\":\"649753154009013/250000000000000\",\"mu_upper\":\"1199547686563/500000000000\",\"triplet_lower\":\"13378564677/200000000000\",\"raw_lower\":\"13378564677/200000000000\",\"dimension_only\":\"46957501799/1000000000000\",\"prior_pair\":\"2555513209/1000000000000\"},{\"T\":\"1/8\",\"b\":\"397/1000\",\"logZ_upper\":\"2645460370467797/1000000000000000\",\"mu_upper\":\"2493830635601/1000000000000\",\"triplet_lower\":\"21604503883/500000000000\",\"raw_lower\":\"21604503883/500000000000\",\"dimension_only\":\"19492194583/1000000000000\",\"prior_pair\":\"0\"},{\"T\":\"3/20\",\"b\":\"189/500\",\"logZ_upper\":\"2693750662647617/1000000000000000\",\"mu_upper\":\"518065163447/200000000000\",\"triplet_lower\":\"19085212357/1000000000000\",\"raw_lower\":\"19085212357/1000000000000\",\"dimension_only\":\"0\",\"prior_pair\":\"0\"},{\"T\":\"4/25\",\"b\":\"371/1000\",\"logZ_upper\":\"108481226579/40000000000\",\"mu_upper\":\"2629397697649/1000000000000\",\"triplet_lower\":\"4658621127/500000000000\",\"raw_lower\":\"4658621127/500000000000\",\"dimension_only\":\"0\",\"prior_pair\":\"0\"},{\"T\":\"33/200\",\"b\":\"367/1000\",\"logZ_upper\":\"680649684640019/250000000000000\",\"mu_upper\":\"2649032711721/1000000000000\",\"triplet_lower\":\"137765273/31250000000\",\"raw_lower\":\"137765273/31250000000\",\"dimension_only\":\"0\",\"prior_pair\":\"0\"},{\"T\":\"21/125\",\"b\":\"183/500\",\"logZ_upper\":\"2725254858992173/1000000000000000\",\"mu_upper\":\"166302785707/62500000000\",\"triplet_lower\":\"727761919/500000000000\",\"raw_lower\":\"727761919/500000000000\",\"dimension_only\":\"0\",\"prior_pair\":\"0\"},{\"T\":\"169/1000\",\"b\":\"73/200\",\"logZ_upper\":\"2727916660358657/1000000000000000\",\"mu_upper\":\"26647870487/10000000000\",\"triplet_lower\":\"469904491/1000000000000\",\"raw_lower\":\"469904491/1000000000000\",\"dimension_only\":\"0\",\"prior_pair\":\"0\"},{\"T\":\"339/2000\",\"b\":\"73/200\",\"logZ_upper\":\"2727916660358657/1000000000000000\",\"mu_upper\":\"53335187043/20000000000\",\"triplet_lower\":\"0\",\"raw_lower\":\"-23171371/1000000000000\",\"dimension_only\":\"0\",\"prior_pair\":\"0\"},{\"T\":\"17/100\",\"b\":\"91/250\",\"logZ_upper\":\"2730584162928137/1000000000000000\",\"mu_upper\":\"10674928801/4000000000\",\"triplet_lower\":\"0\",\"raw_lower\":\"-129095849/250000000000\",\"dimension_only\":\"0\",\"prior_pair\":\"0\"}]")

from fractions import Fraction as F
from itertools import product,combinations,permutations
from collections import Counter,defaultdict
from math import factorial
import json
# exact random vertex ordinal census. For dual edge AB, A neighbors B,C,D,E; B neighbors A,C,F,G.
cnt=Counter()
for p in permutations(range(7)):
 a,b,c,d,e,f,g=p
 L=[i for i,x in enumerate((c,d,e))if x<b];r=len(L);s=sum(x<a for x in(c,f,g))
 if r<s:continue
 w=2 if r>s else 1 # fair tie
 cnt[r,"sel"]+=w
 for j in L:cnt[r,"root","same"if j==0 else"cross"]+=w
 for j,k in combinations(L,2):cnt[r,"leaf","same"if j and k else"cross"]+=w
p=[F(2*cnt[r,"sel"],10080)for r in range(4)]
assert p==[F(1,14),F(121,630),F(97,315),F(3,7)]and sum(p)==1
for r in range(4):
 assert sum(cnt[r,"root",k]for k in("same","cross"))==r*cnt[r,"sel"]
 assert sum(cnt[r,"leaf",k]for k in("same","cross"))==r*(r-1)//2*cnt[r,"sel"]
# actual physical graph via face K4 links on original ring center lattice, independent tetra-neighbor type and triangles.
D=((1,0),(0,1),(-1,1),(-1,0),(0,-1),(1,-1));geometry=[]
for X,Y in ((4,4),(8,6),(16,12),(24,18)):
 R=list(product(range(X),range(Y)));sites={(p,k)for p in R for k in range(6)};N=len(sites);ts=set()
 for u in R:
  for j in range(6):
   v=((u[0]+D[j][0])%X,(u[1]+D[j][1])%Y)
   ts.add(frozenset(((u,j),(u,(j+1)%6),(v,(j+3)%6),(v,(j+4)%6))))
 assert len(ts)==N//2 and all(len(t)==4 for t in ts)
 inc=defaultdict(list);bonds=Counter()
 for t in ts:
  for u in t:inc[u].append(t)
  bonds.update(frozenset(e)for e in combinations(t,2))
 assert set(inc)==sites and all(len(v)==2 for v in inc.values()) and len(bonds)==3*N and set(bonds.values())=={1}
 G={t:set()for t in ts}
 for u,(a,b) in inc.items():
  assert a&b=={u};G[a].add(b);G[b].add(a)
 assert all(len(g)==4 for g in G.values())
 dualtris={frozenset((a,b,c))for a in ts for b,c in combinations(G[a],2)if c in G[b]}
 assert len(dualtris)==N//3
 assert Counter(frozenset(e)for t in dualtris for e in combinations(t,2))==Counter({frozenset((a,b)):1 for a in ts for b in G[a]})
 core=[]
 for t in dualtris:
  z=frozenset(next(iter(a&b))for a,b in combinations(t,2));assert len(z)==3;core.append(z)
 assert Counter(u for t in core for u in t)==Counter({u:1 for u in sites})
 coreedges={frozenset(e)for t in core for e in combinations(t,2)}
 same=set()
 for t in ts:
  for u,v in combinations(t,2):
   a=next(s for s in inc[u]if s!=t);b=next(s for s in inc[v]if s!=t)
   if b in G[a]:same.add(frozenset((u,v)))
  # two distinct paired groups of dual-triangle edges per tetra.
  paired=[(u,v)for u,v in combinations(t,2)if frozenset((u,v)) in same]
  assert len(paired)==2 and len(set(x for d in paired for x in d))==4
 for a in ts:
  for b in G[a]:assert len(G[a]&G[b])==1 and len((G[a]|G[b])-{a,b})==5
 assert same==coreedges and len(same)==N and len(set(bonds)-same)==2*N
 # Exact known zero-crossing variational tiling compatible periods.
 if X%8==0 and Y%6==0 and X>=16 and Y>=12:
  O={1:(0,-1),0:(0,0),5:(0,0),2:(1,-1),3:(1,-1),4:(1,0)}
  owner=lambda u:(((u[0][0]-O[u[1]][0])%X)//8,((u[0][1]-O[u[1]][1])%Y)//6)
  assert set(Counter(owner(u)for u in sites).values())=={288}
  inside=Counter();outside=Counter()
  for u,v in bonds:
   a,b=owner(u),owner(v)
   if a==b:inside[a]+=1
   else:outside[a]+=1;outside[b]+=1
  assert set(inside.values())=={808} and set(outside.values())=={112}
 geometry.append(dict(X=X,Y=Y,N=N,tetra=len(ts),physical_triangles=len(core),same=len(same),cross=len(bonds)-len(same)))
# same-triangle bonds = disjoint K3s; H_triangle=(Jtot^2-6)/2, spectrum [-3,3].
# hence -1<=e_same<=1. Countercheck not allowed use on individual same bond or generic graphs.
assert 2*len(coreedges)>len(sites) and len(coreedges)==len(sites)
S=10**28
def up(x):return F(-(-x.numerator*S//x.denominator),S)
def dn(x,sc=S):return F(x.numerator*sc//x.denominator,sc)
def expint(x):
 if x<0:
  l,h=expint(-x);return dn(1/h),up(1/l)
 assert 0<=x<=8
 p=z=F(1)
 for k in range(1,90):p*=x/k;z+=p
 tail=p*x/90/(1-x/91)
 return dn(z),up(z+tail)
def logunit(x):
 assert 1<=x<=2
 z=(x-1)/(x+1);p=z;w=F()
 for k in range(48):w+=p/(2*k+1);p*=z*z
 return up(2*(w+p/(97*(1-z*z))))
LN2=logunit(F(2))
def loghi(x):
 assert x>=1
 k=0
 while x>2:x/=2;k+=1
 return logunit(up(x))+k*LN2
LN3=loghi(F(3))
def make_ref(nums):
 b=[F()]+[F(x)for x in nums[:3]];k=[F()]+[F(x)for x in nums[3:]];a=[LN3]
 checks=[]
 for r in range(1,4):
  zlogs=[LN3]
  for j in range(1,r+1):
   Z=((2*j-1)*expint(b[r]*(j+1))[1]+(2*j+1)*expint(b[r])[1]+(2*j+3)*expint(-b[r]*j)[1])/(2*j+1)
   zlogs.append(loghi(Z))
  a.append(max(z-k[r]*j*(j+1)for j,z in enumerate(zlogs)))
  assert all(z<=a[r]+k[r]*j*(j+1)for j,z in enumerate(zlogs))
  checks.append([str(z)for z in zlogs])
 A=sum(p[r]*(a[r]+2*r*k[r])for r in range(4))
 cs=2*sum(F(cnt[r,"root","same"],10080)*b[r]+F(cnt[r,"leaf","same"],10080)*2*k[r]for r in range(4))
 cc=sum(F(cnt[r,"root","cross"],10080)*b[r]+F(cnt[r,"leaf","cross"],10080)*2*k[r]for r in range(4))
 # use cross slope and pay exact |cs-cc| from triangle bound
 return dict(A=str(A+abs(cs-cc)),c=str(cc),base_A=str(A),cs=str(cs),cc=str(cc),b=list(map(str,b)),k=list(map(str,k)),a=list(map(str,a)),logs=checks)
P=[
".298533 .530888 .855451 .017221 .085707 .187958",
".302762 .523700 .799236 .000003 .083666 .169530",
".288947 .521778 .817087 .017221 .083124 .175450",
".282373 .441555 .792851 .017221 .061507 .167418",
".275125 .486112 .741435 .017221 .073249 .150558",
".266867 .439567 .693150 .016071 .061000 .135000",
".258616 .439567 .693150 .010749 .061000 .135000",
".256783 .439567 .693150 .009200 .061000 .135000",
".228875 .383957 .683066 .010672 .047454 .131791",
".233073 .439567 .693150 .010643 .061000 .135000",
".249008 .450357 .694183 .000000 .063771 .135329",
"0 0 0 0 0 0" # dimensional entropy control
]
refs=[make_ref(x.split())for x in P]
U=F(-11641813,7812500)
assert all(F(r["A"])+F(r["c"])*U>0 for r in refs)
def select(alpha):
 candidates=[((alpha-U)/(F(z["A"])+F(z["c"])*alpha),i)for i,z in enumerate(refs)if F(z["A"])+F(z["c"])*alpha>0]
 T,i=max(candidates);t=dn(T,10**6);z=refs[i];a,c=F(z["A"]),F(z["c"])
 assert t>0 and 1-t*c>0 and U+t*(a+c*alpha)<alpha
 # exact next grid nonwin for all frozen references
 assert all(U+(t+F(1,10**6))*(F(z["A"])+F(z["c"])*alpha)>=alpha for z in refs)
 return t,i,alpha-U-t*(a+c*alpha)
classes=[]
for name,m,old in [("depth>=3",F(-123,100),F(".270")),("depth>=4",F(-1247,1000),F(".254")),("depth>=6",F(-67,50),F(".162")),("fixed original hexagon-ring separable",F("-1.486221"),F(".004902242")),("positive average local tetra triplet",F(-4,3),F(".169"))]:
 t,i,margin=select(m);assert t>old
 classes.append(dict(class_name=name,alpha=str(m),previous=str(old),T=str(t),selected=i,strict_margin=str(margin)))
old=OLD
rows=[]
for T,prior in [(F(r["T"]),F(r["triplet_lower"]))for r in old]+[(F(x),F(0))for x in (".175",".18",".182",".183",".19",".2")]:
 vals=[((U+T*F(z["A"]))/(1-T*F(z["c"])),i)for i,z in enumerate(refs)if 1-T*F(z["c"])>0]
 e,i=min(vals);p1=max(F(0),dn(-F(4,3)-e,10**12))
 rows.append(dict(T=str(T),prior=str(prior),new=str(p1),strict=p1>prior,selected=i,positive=p1>0))
# control: zero temperature same p1 (outward round), high T unresolved; generic all-state bound 0.
assert rows[0]["new"]==rows[0]["prior"] and not rows[0]["strict"]
assert rows[-1]["new"]==rows[-2]["new"]=="0"
assert all(r["strict"] for r in rows[1:13])

# Two controlled entropy comparisons using same frozen local references: random physical-site ordering
# (uniform 7-site rank, choose max earlier neighbors), and unrestricted per-bond [-2,1] reserve.
site_p=[F(1,7),F(8,35),F(19,70),F(5,14)]
assert sum(site_p)==1
site_sim=[]
for z in refs:
 a,b,k=[list(map(F,z[x]))for x in ("a","b","k")]
 a0=sum(site_p[r]*(a[r]+2*r*k[r])for r in range(4))
 c0=sum(site_p[r]*(r*b[r]+r*(r-1)*k[r])/3 for r in range(4))
 # generic per-bond bound on the same-type energy has -2 <= e_same <=1
 aa=F(z["base_A"]);cs,cc=F(z["cs"]),F(z["cc"]);generic=aa+(cs-cc)*(1 if cs>=cc else -2)
 site_sim.append((a0,c0,generic,cc))
controls=[]
for row in classes:
 alpha=F(row["alpha"]);t=F(row["T"])
 st=max((alpha-U)/(a+c*alpha)for a,c,_,__ in site_sim)
 ge=max((alpha-U)/(a+c*alpha)for _,__,a,c in site_sim)
 tt=dn(st,10**6);gg=dn(ge,10**6)
 assert t>=tt and t>=gg
 controls.append(dict(class_name=row["class_name"],random_site_order_T=str(tt),generic_bond_reserve_T=str(gg),dual_rank_triangle_T=str(t)))

# At exact last positive-grid cut, certify local average p1 with same affine bound.
t=F(classes[-1]["T"]);z=refs[classes[-1]["selected"]]
e=(U+t*F(z["A"]))/(1-t*F(z["c"]))
bound=dn(-F(4,3)-e,10**12);assert bound>0
rows.append(dict(T=str(t),prior="0",new=str(bound),strict=True,selected=classes[-1]["selected"],positive=True))
print(json.dumps(dict(U=str(U),geometry=geometry,rank_weights=list(map(str,p)),local_counts={str(k):v for k,v in sorted(cnt.items())},references=refs,classes=classes,triplet=rows,controls=controls),indent=2))
