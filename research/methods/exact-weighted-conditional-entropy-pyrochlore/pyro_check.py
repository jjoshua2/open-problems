from entropy_cover import *

import json
from fractions import Fraction as F
from itertools import product,combinations,permutations
from collections import Counter,defaultdict
# pyrochlore exact diamond finite graph, rank selection and physical automorphism orbit census.
d=[(0,0,0),(1,0,0),(0,1,0),(0,0,1)]
geometry=[]
def check_geom(L):
 cells=list(product(range(L),repeat=3));sites=[(a,i)for a in cells for i in range(4)];N=len(sites);SS=set(sites)
 plus=lambda a,b:tuple((x+y)%L for x,y in zip(a,b))
 neg=lambda a:tuple(-x for x in a)
 A={a:[(a,i)for i in range(4)]for a in cells}
 B={b:[(plus(b,neg(d[i])),i)for i in range(4)]for b in cells}
 # actual physical bonds as tetra pairs
 edges=Counter(frozenset((x,y))for t in list(A.values())+list(B.values())for x,y in combinations(t,2))
 assert len(edges)==3*N and set(edges.values())=={1}
 incid=Counter(x for t in list(A.values())+list(B.values())for x in t);assert incid==Counter({x:2 for x in sites})
 f0=lambda a:a[0]+2*a[1]+4*a[2]
 key=lambda x:(2*f0(x[0])+f0(d[x[1]]),x)
 ordered=sorted(sites,key=key);past={x:i for i,x in enumerate(ordered)}
 c=Counter()
 for x in sites:
  a,i=x;b=plus(a,d[i]);LA=[y for y in A[a]if past[y]<past[x]];LB=[y for y in B[b]if past[y]<past[x]]
  assert len(LA)==i
  if all(v>0 for v in b):assert len(LB)==3-i
  if i>=2:leaf=LA
  elif all(v>0 for v in b):leaf=LB
  else:leaf=[]
  r=len(leaf);assert r in (0,2,3);c[r]+=1
  assert all(frozenset((x,y))in edges and past[y]<past[x]for y in leaf)
  assert all(frozenset((y,z))in edges for y,z in combinations(leaf,2))
 assert c[2]==c[3]==L**3+(L-1)**3 and c[0]==N-c[2]-c[3]
 # Actual vertex maps: translated orientations, full graph automorphisms.
 maps=[]
 for p in permutations(range(4)):
  cols=[tuple(x-y for x,y in zip(d[p[j]],d[p[0]]))for j in range(1,4)]
  def M(a):return tuple(sum(a[j]*cols[j][i]for j in range(3))%L for i in range(3))
  for inv in (False,True):
   def mapv(x):
    a,i=x;z=M(a);q=p[i]
    return (plus(neg(z),neg(d[q]))if inv else z,q)
   g={x:mapv(x)for x in sites};assert set(g.values())==SS
   assert {frozenset(g[x]for x in bond)for bond in edges}==set(edges);maps.append(g)
 for t in d[1:]:
  g={x:(plus(x[0],t),x[1])for x in sites};assert {frozenset(g[x]for x in bond)for bond in edges}==set(edges);maps.append(g)
 # BFS edge orbit using all 48 rotations/inversion and generator translations.
 seed=next(iter(edges));seen={seed};queue=[seed]
 for e in queue:
  for g in maps:
   q=frozenset(g[x]for x in e)
   if q not in seen:seen.add(q);queue.append(q)
 assert seen==set(edges)
 return dict(L=L,N=N,bonds=len(edges),counts={str(k):v for k,v in c.items()},good_fraction=str(F(c[2]+c[3],N)))
for L in (4,6,8):geometry.append(check_geom(L))
# Local reference mixture per good root. In orientation average physical bond transitivity,
# each rank contributes r*b + binom(r,2)*2kappa; divide 3 bonds/site.
def line(refs,pr):
 return weighted_line([(w,(r["const"],(r["r"]*r["root"]+comb(r["r"],2)*r["leaf"])/3))for r,w in zip(refs,pr)])
def ref(S,r,params):return conditional_reference(S,r,*map(F,params))
def rr(r):
 return dict(a=str(r["const"]),root=str(r["root"]),leaf=str(r["leaf"]),intercept=str(r["intercept"]),local_jlogs={str(j):str(x)for j,x in r["jlogs"].items()})
def asline(z):return [str(a)for a in z]
def frozen(s):
 return [tuple(row.split(","))for row in s.split(";")]
# Numeric proposals only, rounded to six digits; common λ ablation, free separate affine slopes/intercepts; separate λ.
rowspec=[
("1/2","-.4886423","-.412",".142",4,".875,.108196",".975,.128545;.975,.116297",".823,.091526;1.121,.148994",".64"),
("1/2","-.4886423","-.436",".102",6,".941,.126016","1.065,.153143;1.065,.136192",".886,.106159;1.24,.177056",".674"),
("1/2","-.4886423","-.473",".0328",8,"1.049,.158290","1.219,.199505;1.219,.172031",".99,.132511;1.444,.226976",".725"),
("1","-1.462948907","-1.23",".265",3,".485,.081294",".479,.071329;.479,.071329",".391,.049098;.570,.097057",".295"),
("1","-1.462948907","-1.247",".248",4,".485,.081294",".490,.074306;.490,.074306",".399,.050992;.587,.102110",".299"),
("1","-1.462948907","-1.305",".188",6,".485,.081294",".532,.086024;.532,.086024",".425,.057330;.650,.121382",".313")]

# Pure combinatorial random-dual control: eight distinct tetra labels in disjoint A/B-side sets,
# exact all 8! relative orders (no common neighbor because bipartite diamond).
rc=Counter()
for ranks in permutations(range(8)):
 a,b,*z=ranks
 rA=sum(x<b for x in z[:3]);rB=sum(x<a for x in z[3:])
 rc[max(rA,rB)]+=1
assert [F(rc[r],40320)for r in range(4)]==[F(1,16),F(3,16),F(5,16),F(7,16)]

rows=[]
for spin,U,alpha,prev,depth,old,common,sep,b1 in rowspec:
 S,U,alpha,prev=map(F,(spin,U,alpha,prev));zero=conditional_reference(S,0,0,0);dlog=zero["const"]
 oldr=[ref(S,r,old.split(","))for r in(2,3)]
 # previous fixed-intercept log(local d) is valid by prior strict proof. Recheck with log bounds here.
 for z in oldr:
  assert z["intercept"]<=dlog
  z["const"]=dlog+z["r"]*S*(S+1)*z["leaf"]/2;z["intercept"]=dlog
 commonr=[ref(S,r,p)for r,p in zip((2,3),frozen(common))]
 sepr=[ref(S,r,p)for r,p in zip((2,3),frozen(sep))]
 r1=ref(S,1,(b1,"0"))
 prior=line(oldr,[F(1,2)]*2);commons=line(commonr,[F(1,2)]*2);selected=line(sepr,[F(1,2)]*2)
 # random dual tetra priorities alternative (no shared neighbors in bipartite diamond):
 # compare 8 independent labels, rank1/rank2 each uniform0..3, max weights (1,3,5,7)/16.
 random=line([zero,r1,*sepr],[F(1,16),F(3,16),F(5,16),F(7,16)])
 oldT=class_cut(U,alpha,prior);commonT=class_cut(U,alpha,commons);T=class_cut(U,alpha,selected);rndT=class_cut(U,alpha,random)
 assert T>commonT>=oldT>=prev and T>rndT
 a,c=selected;assert U+T*(a+c*alpha)<alpha
 # next-grid failure of this selected line only
 assert U+(T+F(1,10**6))*(a+c*alpha)>=alpha
 # finite seam correction: fraction f_L of good ranks, each r equal; exact no generic finite energy assumption.
 finite=[]
 for g in geometry:
  fL=F(g["good_fraction"]);finite_line=weighted_line([(fL,selected),(1-fL,(dlog,F(0)))])
  t=class_cut(U,alpha,finite_line);assert t<T
  finite.append(dict(L=g["L"],line=asline(finite_line),conditional_T_if_same_U=str(t)))
 # explicit finite-size seam threshold: want T*(1-f)*(dlog-(a+c alpha)) < strict TDL gap/2.
 margin=alpha-U-T*(a+c*alpha);assert margin>0
 Sgap=dlog-(a+c*alpha);assert Sgap>0
 # 1-f_L <= 3/(2 L); choose L strict reserve half margin, separately U_N-U<margin/2 needed.
 Lgt=3*T*Sgap/margin
 Lmin=Lgt.numerator//Lgt.denominator+1
 assert F(3,2*Lmin)*T*Sgap < margin/2
 rows.append(dict(spin=spin,depth=depth,U=str(U),alpha=str(alpha),previous=str(prev),old_recomputed_T=str(oldT),common_lambda_free_intercept_T=str(commonT),separate_rank_T=str(T),random_dual_nonwin_T=str(rndT),line=asline(selected),rank_refs=[rr(z)for z in sepr],local_resultant_sectors=sum(len(z["jlogs"])for z in sepr),margin=str(margin),finite_seam=finite,sufficient_L_if_upper_error_lt_half_margin=Lmin))
print(json.dumps(dict(geometry=geometry,random_rank_counts={str(k):v for k,v in rc.items()},rows=rows),indent=2))
