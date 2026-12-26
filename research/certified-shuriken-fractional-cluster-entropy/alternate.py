from fractions import Fraction as F
from collections import Counter,defaultdict
from itertools import combinations
import json
R=json.loads("[{\"id\":\"Heisenberg/shuriken_96_P\",\"source\":\"28f0b949f19903344fdc6ff3cb7c8049e1c573c5\",\"geometry\":{\"sites\":96,\"edges\":192,\"triangles\":64,\"patches\":96,\"siteCover\":5,\"bondCover\":3},\"class\":\"depth5\",\"alpha\":\"-8439/20000\",\"upper\":\"-9873772449421112678909083992775377373612381680362861/23250998941808012005025625418237428697442968987849056\",\"lambda\":\"48/25\",\"entropy_at_class_upper\":\"2574063739537288949365463553501/5000000000000000000000000000000\",\"triangle_lambda\":\"823/500\",\"triangle_entropy_upper\":\"553425043553916098782300548727/1000000000000000000000000000000\",\"old_T\":\"3871/1000000\",\"exact_global_ln2_T\":\"3909/1000000\",\"triangle_T\":\"4897/1000000\",\"bowtie_T\":\"329/62500\"},{\"id\":\"Heisenberg/shuriken_96_P\",\"source\":\"28f0b949f19903344fdc6ff3cb7c8049e1c573c5\",\"geometry\":{\"sites\":96,\"edges\":192,\"triangles\":64,\"patches\":96,\"siteCover\":5,\"bondCover\":3},\"class\":\"depth4\",\"alpha\":\"-383/1000\",\"upper\":\"-9873772449421112678909083992775377373612381680362861/23250998941808012005025625418237428697442968987849056\",\"lambda\":\"1493/1000\",\"entropy_at_class_upper\":\"1385682317271680859080661263891/2500000000000000000000000000000\",\"triangle_lambda\":\"673/500\",\"triangle_entropy_upper\":\"582399792262510601797163107549/1000000000000000000000000000000\",\"old_T\":\"29757/500000\",\"exact_global_ln2_T\":\"30051/500000\",\"triangle_T\":\"71531/1000000\",\"bowtie_T\":\"75161/1000000\"},{\"id\":\"Heisenberg/shuriken_96_P\",\"source\":\"28f0b949f19903344fdc6ff3cb7c8049e1c573c5\",\"geometry\":{\"sites\":96,\"edges\":192,\"triangles\":64,\"patches\":96,\"siteCover\":5,\"bondCover\":3},\"class\":\"original-square/connector\",\"alpha\":\"-313/750\",\"upper\":\"-9873772449421112678909083992775377373612381680362861/23250998941808012005025625418237428697442968987849056\",\"lambda\":\"232/125\",\"entropy_at_class_upper\":\"325025019490752353602996917701/625000000000000000000000000000\",\"triangle_lambda\":\"401/250\",\"triangle_entropy_upper\":\"1671528847398561184689406952483/3000000000000000000000000000000\",\"old_T\":\"5233/500000\",\"exact_global_ln2_T\":\"1057/100000\",\"triangle_T\":\"13149/1000000\",\"bowtie_T\":\"1761/125000\"},{\"id\":\"Heisenberg/shuriken_216_P\",\"source\":\"acaa18306c491e38a86790a4f3342295f9948f89\",\"geometry\":{\"sites\":216,\"edges\":432,\"triangles\":144,\"patches\":216,\"siteCover\":5,\"bondCover\":3},\"class\":\"depth5\",\"alpha\":\"-8439/20000\",\"upper\":\"-10159250790706861225885584801620071349724866059775648435420233/23987895028873475973238224148633401974821708125433069942378560\",\"lambda\":\"48/25\",\"entropy_at_class_upper\":\"2574063739537288949365463553501/5000000000000000000000000000000\",\"triangle_lambda\":\"823/500\",\"triangle_entropy_upper\":\"553425043553916098782300548727/1000000000000000000000000000000\",\"old_T\":\"559/250000\",\"exact_global_ln2_T\":\"1129/500000\",\"triangle_T\":\"2829/1000000\",\"bowtie_T\":\"3041/1000000\"},{\"id\":\"Heisenberg/shuriken_216_P\",\"source\":\"acaa18306c491e38a86790a4f3342295f9948f89\",\"geometry\":{\"sites\":216,\"edges\":432,\"triangles\":144,\"patches\":216,\"siteCover\":5,\"bondCover\":3},\"class\":\"depth4\",\"alpha\":\"-383/1000\",\"upper\":\"-10159250790706861225885584801620071349724866059775648435420233/23987895028873475973238224148633401974821708125433069942378560\",\"lambda\":\"1493/1000\",\"entropy_at_class_upper\":\"1385682317271680859080661263891/2500000000000000000000000000000\",\"triangle_lambda\":\"673/500\",\"triangle_entropy_upper\":\"582399792262510601797163107549/1000000000000000000000000000000\",\"old_T\":\"57879/1000000\",\"exact_global_ln2_T\":\"58451/1000000\",\"triangle_T\":\"34783/500000\",\"bowtie_T\":\"73097/1000000\"},{\"id\":\"Heisenberg/shuriken_216_P\",\"source\":\"acaa18306c491e38a86790a4f3342295f9948f89\",\"geometry\":{\"sites\":216,\"edges\":432,\"triangles\":144,\"patches\":216,\"siteCover\":5,\"bondCover\":3},\"class\":\"original-square/connector\",\"alpha\":\"-313/750\",\"upper\":\"-10159250790706861225885584801620071349724866059775648435420233/23987895028873475973238224148633401974821708125433069942378560\",\"lambda\":\"232/125\",\"entropy_at_class_upper\":\"325025019490752353602996917701/625000000000000000000000000000\",\"triangle_lambda\":\"401/250\",\"triangle_entropy_upper\":\"1671528847398561184689406952483/3000000000000000000000000000000\",\"old_T\":\"8831/1000000\",\"exact_global_ln2_T\":\"8919/1000000\",\"triangle_T\":\"2219/200000\",\"bowtie_T\":\"743/62500\"},{\"id\":\"Heisenberg/shuriken_384_P\",\"source\":\"cc5218ccb4fbb2dc1043ea7c8652c258e36ae48f\",\"geometry\":{\"sites\":384,\"edges\":768,\"triangles\":256,\"patches\":384,\"siteCover\":5,\"bondCover\":3},\"class\":\"depth5\",\"alpha\":\"-8439/20000\",\"upper\":\"-3068344487545886434728340149393826206533222349769483/7270299201563852628310959649386160529320229225289024\",\"lambda\":\"48/25\",\"entropy_at_class_upper\":\"2574063739537288949365463553501/5000000000000000000000000000000\",\"triangle_lambda\":\"823/500\",\"triangle_entropy_upper\":\"553425043553916098782300548727/1000000000000000000000000000000\",\"old_T\":\"63/500000\",\"exact_global_ln2_T\":\"127/1000000\",\"triangle_T\":\"159/1000000\",\"bowtie_T\":\"171/1000000\"},{\"id\":\"Heisenberg/shuriken_384_P\",\"source\":\"cc5218ccb4fbb2dc1043ea7c8652c258e36ae48f\",\"geometry\":{\"sites\":384,\"edges\":768,\"triangles\":256,\"patches\":384,\"siteCover\":5,\"bondCover\":3},\"class\":\"depth4\",\"alpha\":\"-383/1000\",\"upper\":\"-3068344487545886434728340149393826206533222349769483/7270299201563852628310959649386160529320229225289024\",\"lambda\":\"1493/1000\",\"entropy_at_class_upper\":\"1385682317271680859080661263891/2500000000000000000000000000000\",\"triangle_lambda\":\"673/500\",\"triangle_entropy_upper\":\"582399792262510601797163107549/1000000000000000000000000000000\",\"old_T\":\"6971/125000\",\"exact_global_ln2_T\":\"176/3125\",\"triangle_T\":\"6703/100000\",\"bowtie_T\":\"70431/1000000\"},{\"id\":\"Heisenberg/shuriken_384_P\",\"source\":\"cc5218ccb4fbb2dc1043ea7c8652c258e36ae48f\",\"geometry\":{\"sites\":384,\"edges\":768,\"triangles\":256,\"patches\":384,\"siteCover\":5,\"bondCover\":3},\"class\":\"original-square/connector\",\"alpha\":\"-313/750\",\"upper\":\"-3068344487545886434728340149393826206533222349769483/7270299201563852628310959649386160529320229225289024\",\"lambda\":\"232/125\",\"entropy_at_class_upper\":\"325025019490752353602996917701/625000000000000000000000000000\",\"triangle_lambda\":\"401/250\",\"triangle_entropy_upper\":\"1671528847398561184689406952483/3000000000000000000000000000000\",\"old_T\":\"6721/1000000\",\"exact_global_ln2_T\":\"6787/1000000\",\"triangle_T\":\"2111/250000\",\"bowtie_T\":\"9047/1000000\"}]");P=json.loads("[{\"id\":\"Heisenberg/shuriken_96_P\",\"sha\":\"28f0b949f19903344fdc6ff3cb7c8049e1c573c5\",\"L\":4,\"block_sites\":48,\"blocks\":2,\"periodic_x\":true,\"inside\":176,\"cross\":16,\"U\":\"-9873772449421112678909083992775377373612381680362861/23250998941808012005025625418237428697442968987849056\",\"raw_total\":\"-39495089797684450715636335971101509494449526721451444/242197905643833458385683598106639882265030926956761\",\"class_floor\":\"-8439/20000\",\"gap\":\"1230731365726992448994557569337779975123455389452184/454121073082187734473156746449949779246932988043926875\",\"thermal_depth5\":\"3871/1000000\",\"conditional_nonclass_weight\":\"9845850925815939591956460554702239800987643115617472000/99647242121136755950163417085416740120419409246893221469\",\"depth4_sufficient\":\"29757/500000\",\"ring_sufficient\":\"5233/500000\"},{\"id\":\"Heisenberg/shuriken_216_P\",\"sha\":\"acaa18306c491e38a86790a4f3342295f9948f89\",\"L\":6,\"block_sites\":72,\"blocks\":3,\"periodic_x\":true,\"inside\":396,\"cross\":36,\"U\":\"-10159250790706861225885584801620071349724866059775648435420233/23987895028873475973238224148633401974821708125433069942378560\",\"raw_total\":\"-10159250790706861225885584801620071349724866059775648435420233/27763767394529486080136833505362733767154754774806793914790\",\"class_floor\":\"-8439/20000\",\"gap\":\"4694810409212254872214515263025923306105789531145571654199951/2998486878609184496654778018579175246852713515679133742797320000\",\"thermal_depth5\":\"559/250000\",\"conditional_nonclass_weight\":\"586851301151531859026814407878240413263223691393196456774993875/10280537149827484735618155545050095771978042242019585972211321419\",\"depth4_sufficient\":\"57879/1000000\",\"ring_sufficient\":\"8831/1000000\"},{\"id\":\"Heisenberg/shuriken_384_P\",\"sha\":\"cc5218ccb4fbb2dc1043ea7c8652c258e36ae48f\",\"L\":8,\"block_sites\":48,\"blocks\":8,\"periodic_x\":false,\"inside\":672,\"cross\":96,\"U\":\"-3068344487545886434728340149393826206533222349769483/7270299201563852628310959649386160529320229225289024\",\"raw_total\":\"-24546755900367091477826721195150609652265778798155864/37866141674811732439119581507219586090209527215047\",\"class_floor\":\"-8439/20000\",\"gap\":\"401087153761761382831703334584856991594767599237077/4543937000977407892694349780866350330825143265805640000\",\"thermal_depth5\":\"63/500000\",\"conditional_nonclass_weight\":\"50135894220220172853962916823107123949345949904634625/15579228803126116265694530299933847085508815572559572163\",\"depth4_sufficient\":\"6971/125000\",\"ring_sufficient\":\"6721/1000000\"}]");SRC=json.loads("[{\"id\":\"Heisenberg/shuriken_96_P\",\"sha\":\"28f0b949f19903344fdc6ff3cb7c8049e1c573c5\",\"live\":\"28f0b949f19903344fdc6ff3cb7c8049e1c573c5\",\"pin\":\"28f0b949f19903344fdc6ff3cb7c8049e1c573c5\",\"model\":\"Heisenberg\",\"lattice\":\"shuriken\",\"N\":96,\"boundary\":\"P\",\"params\":{}},{\"id\":\"Heisenberg/shuriken_216_P\",\"sha\":\"acaa18306c491e38a86790a4f3342295f9948f89\",\"live\":\"acaa18306c491e38a86790a4f3342295f9948f89\",\"pin\":\"acaa18306c491e38a86790a4f3342295f9948f89\",\"model\":\"Heisenberg\",\"lattice\":\"shuriken\",\"N\":216,\"boundary\":\"P\",\"params\":{}},{\"id\":\"Heisenberg/shuriken_384_P\",\"sha\":\"cc5218ccb4fbb2dc1043ea7c8652c258e36ae48f\",\"live\":\"cc5218ccb4fbb2dc1043ea7c8652c258e36ae48f\",\"pin\":\"cc5218ccb4fbb2dc1043ea7c8652c258e36ae48f\",\"model\":\"Heisenberg\",\"lattice\":\"shuriken\",\"N\":384,\"boundary\":\"P\",\"params\":{}}]")
def edges(T):return [tuple(sorted(x))for x in combinations(T,2)]
def geom(L):
 # Actual square-kagome primitive vertices labelled corners A,B,C,D clockwise from bottom-left
 # and connectors E below, F on right. Four triangles per cell listed directly.
 def s(i,j,a):return (i%L,j%L,a)
 T=[]
 for i in range(L):
  for j in range(L):
   A,B,C,D,E,Fc=[s(i,j,k)for k in range(6)]
   T.extend([(A,D,E),(s(i,j-1,1),s(i,j-1,2),E),(C,D,Fc),(s(i+1,j,0),s(i+1,j,1),Fc)])
 assert len({tuple(sorted(t))for t in T})==4*L*L
 ec=Counter(e for t in T for e in edges(t));assert set(ec.values())=={1}
 site=Counter(v for t in T for v in t);assert len(site)==6*L*L and set(site.values())=={2}
 # Compare literal torus coordinate metric: NN distance2 squared only corners
 # within same square (side); distance sqrt2 corner-connector. No inferred edge from degree alone.
 coords=[(-1,-1),(-1,1),(1,1),(1,-1),(0,-2),(2,0)]
 def pos(v):
  i,j,a=v;x,y=coords[a];return (4*i+x,4*j+y)
 brute=set()
 for a,b in combinations(site,2):
  u,v=pos(a),pos(b);d=[min((x-y)%(4*L),(y-x)%(4*L))for x,y in zip(u,v)]
  ds=sum(x*x for x in d)
  if (ds==2 and (a[2]<4)!=(b[2]<4))or(ds==4 and a[:2]==b[:2] and a[2]<4 and b[2]<4):brute.add(tuple(sorted((a,b))))
 assert brute==set(ec)
 pc=Counter();pe=Counter();by=defaultdict(list)
 for t in T:
  for v in t:by[v].append(t)
 for v,ts in by.items():
  u=set(ts[0])|set(ts[1]);assert len(u)==5 and set(ts[0])&set(ts[1])=={v}
  pc.update(u);pe.update(edges(ts[0])+edges(ts[1]))
 assert set(pc.values())=={5} and set(pe)==set(ec) and set(pe.values())=={3}
 # Independent normal exact fractional coverage.
 assert all(F(x,2)==1 for x in site.values())
 assert all(F(x,5)==1 for x in pc.values())
 return dict(sites=len(site),edges=len(ec),triangles=len(T),patches=len(by),siteCover=5,bondCover=3)
def spectrum(n,E,es):
 D=1<<n
 # Spin exchange identity raw 4S.S=2 SWAP-I on full tensor space, independently check
 # minimal polynomial and all distinct-eigenvalue multiplicities via Lagrange trace.
 def apply(v):
  w=[-len(E)*x for x in v]
  for i,j in E:
   for k,z in enumerate(v):
    t=k
    if ((k>>i)^(k>>j))&1:t^=(1<<i)|(1<<j)
    w[t]+=2*z
  return w
 def mulshift(v,e):return [a-e*b for a,b in zip(apply(v),v)]
 hist=Counter()
 for k in range(D):
  u=[int(i==k)for i in range(D)];v=u
  for e in es:v=mulshift(v,e)
  assert not any(v)
  for e in es:
   v=u;d=1
   for f in es:
    if e!=f:v=mulshift(v,f);d*=e-f
   hist[e]+=F(v[k],d)
 assert sum(hist.values())==D and all(v.denominator==1 for v in hist.values())
 return sorted((x,int(y))for x,y in hist.items())
bow=spectrum(5,[(0,1),(0,2),(1,2),(0,3),(0,4),(3,4)],[-6,-4,-2,0,2,4,6]);tri=spectrum(3,[(0,1),(0,2),(1,2)],[-3,3])
assert bow==[(-6,6),(-4,4),(-2,2),(0,8),(2,2),(4,4),(6,6)] and tri==[(-3,4),(3,4)]
# Directed 120 positive exp terms, outward rounding at 45 decimal places. Alternative log atanh 96 terms.
M=10**45
def dn(x):return F((x*M).__floor__(),M)
def up(x):return F((x*M).__ceil__(),M)
def expneg(x):
 assert 0<=x<8
 t=s=F(1)
 for k in range(1,121):t*=x/k;s+=t
 err=t*x/121/(1-x/122)
 return dn(1/(s+err)),up(1/s)
def logunit(x):
 assert 1<=x<=2
 z=(x-1)/(x+1);z2=z*z;p=z;s=F(0)
 for k in range(96):s+=p/(2*k+1);p*=z2
 return dn(2*s),up(2*(s+p/(193*(1-z2))))
L2=logunit(F(2))
def log(x):
 k=0
 while x>2:x/=2;k+=1
 a,b=logunit(x)
 return a+k*L2[0],b+k*L2[1]
def Z(spec,lam):
 e0=min(e for e,m in spec);a=b=F(0)
 for e,m in spec:
  l,h=expneg(lam*F(e-e0,4));a+=m*l;b+=m*h
 return log(a)[0]-lam*e0/4,log(b)[1]-lam*e0/4
G={x['id']:geom(x['L'])for x in P};A={x['id']:x for x in P}
for s in SRC:
 assert s['sha']==s['pin']==s['live']==A[s['id']]['sha'] and s['N']==G[s['id']]['sites'] and s['boundary']=='P' and s['lattice']=='shuriken' and s['params']=={}
for p in P:
 assert F(p['raw_total'])==4*G[p['id']]['sites']*F(p['U'])
 assert F(p['gap'])==F(p['class_floor'])-F(p['U'])
C={'depth5':(F(-8439,20000),'thermal_depth5'),'depth4':(F(-383,1000),'depth4_sufficient'),'original-square/connector':(F(-313,750),'ring_sufficient')}
results=[]
for x in R:
 p=A[x['id']];alpha,k=C[x['class']];u=F(p['U']);g=alpha-u;assert g>0
 assert x['geometry']==G[x['id']] and F(x['upper'])==u and F(x['alpha'])==alpha and x['source']==p['sha'] and F(x['old_T'])==F(p[k])
 b=F(x['lambda']);t=F(x['triangle_lambda'])
 bl,bh=Z(bow,b);tl,th=Z(tri,t)
 cl,ch=bl/5+3*b*alpha/5,bh/5+3*b*alpha/5
 dl,dh=tl/3+t*alpha/2,th/3+t*alpha/2
 # Author upper lies above independent upper, both exact.
 assert 0<cl<=ch<=F(x['entropy_at_class_upper'])<dl<=dh<=F(x['triangle_entropy_upper'])<L2[0]
 res={}
 for key,lo,hi,slope in [('bowtie_T',cl,ch,3*b/5),('triangle_T',dl,dh,t/2),('exact_global_ln2_T',L2[0],L2[1],F(0))]:
  T=F(x[key]);assert (1-T*slope)>0 and g-T*hi>0 and T>F(p[k])
  assert g-(T+F(1,10**6))*lo<0 # stronger: tighter lower establishes grid nonwin
  res[key]=str(T)
 assert F(x['bowtie_T'])>F(x['triangle_T'])>F(x['exact_global_ln2_T'])
 results.append(dict(id=x['id'],cls=x['class'],**res,bow_margin_lower=str(dn(g-F(x['bowtie_T'])*ch)),next_margin_upper=str(up(g-(F(x['bowtie_T'])+F(1,10**6))*cl))))
print('geometry',G,'spectra',bow,tri)
print(json.dumps(results,separators=(',',':')))
print('PASS all 9: both local thresholds, global comparator, actual strict margins and next-grid nonwins independently')
