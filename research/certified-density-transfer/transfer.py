"""Transfer exact weighted-cluster proofs to official finite QMBL instances.
Run without network; instance metadata snapshot is inputs.json.
Prior local PSD witnesses are independently checked scripts, see README.
"""
from fractions import Fraction as F
from itertools import product
from collections import Counter
from functools import lru_cache
from math import factorial
import json,csv,sys
from pathlib import Path
Q=100000
def frac(n):return F(n,Q)
# family, label, shape (Lx,Ly), bond classes, site U weights (None for tJ),
# site chemical potentials, c, total bond weight, site types (outer vs inner or 3x3 categories)
def candidate(model,label,shape,w,U,mu,c,divisor,classes):
 return dict(model=model,label=label,shape=shape,w=w,U=U,mu=mu,c=F(c),divisor=divisor,classes=classes)
C=[
 candidate("Hubbard","uniform_2x3",(2,3),[F(1)]*3,[F(14,3)]*2,[F(197,200)]*2,F(-9181,1000),7,"rect"),
 candidate("Hubbard","weighted_2x3",(2,3),[frac(x) for x in [63682,168820,100954]],[frac(x) for x in [308411,783178]],[frac(x) for x in [49779,193059]],frac(-892570),7,"rect"),
 candidate("Hubbard","weighted_2x4",(2,4),[frac(x) for x in [54743,156385,81386,126100]],[frac(x) for x in [262738,737262]],[frac(x) for x in [55482,154786]],frac(-1252210),10,"rect"),
 candidate("Hubbard","weighted_2x4_half",(2,4),[frac(x) for x in [12821,177491,74922,159844]],[frac(x) for x in [11726,988274]],[frac(x) for x in [5863,494137]],frac(-2380800),10,"rect"),
 candidate("tJ","uniform_2x4",(2,4),[F(1)]*4,None,[frac(-126297)]*2,frac(-271725),10,"rect"),
 candidate("tJ","weighted_2x4",(2,4),[frac(x) for x in [41741,161501,75457,145844]],None,[frac(-54309),frac(-188561)],frac(-265708),10,"rect"),
 candidate("tJ","weighted_3x3",(3,3),[frac(180470),frac(59765)],None,[frac(-40378),frac(-122384),frac(-363982)],frac(-329110),6,"square"),
]
def bond_shape(c):
 a,b=c["shape"]
 if c["classes"]=="square":
  edges=[(x*b+y,(x+1)*b+y,0 if y==1 else 1) for x in range(a-1) for y in range(b)]
  edges += [(x*b+y,x*b+y+1,0 if x==1 else 1) for x in range(a) for y in range(b-1)]
  st=[int(k//3==1)+int(k%3==1) for k in range(a*b)]
 else:
  edges=[(x*b+y,(x+1)*b+y,0 if y in (0,b-1) else 1) for x in range(a-1) for y in range(b)]
  edges += [(x*b+y,x*b+y+1,2 if (b==3 or y in (0,b-2)) else 3) for x in range(a) for y in range(b-1)]
  st=[0 if k%b in (0,b-1) else 1 for k in range(a*b)]
 return edges,st
def geometry(periods):
 (ux,uy),(vx,vy)=periods
 det=abs(ux*vy-uy*vx)
 def key(x,y):return ((vy*x-vx*y)%det,(-uy*x+ux*y)%det)
 if uy==vx==0:
  lattice={(x,y):key(x,y) for x in range(ux) for y in range(vy)}
 else:
  lattice={}
  for x,y in product(range(det),repeat=2):
   k=key(x,y)
   if k not in lattice:lattice[k]=(x,y)
  lattice={v:k for k,v in lattice.items()}
 assert len(lattice)==det and len(set(lattice.values()))==det
 V=set(lattice.values())
 def add(k,dx,dy):
  a,b=key(dx,dy)
  return ((k[0]+a)%det,(k[1]+b)%det)
 G={tuple(sorted((v,add(v,i,j)))) for v in V for i,j in [(1,0),(0,1)]}
 assert len(G)==2*det and all(a!=b for a,b in G) and Counter(v for e in G for v in e)=={v:4 for v in V}
 return det,lattice,key,G
@lru_cache(None)
def coverage(periods,boundary,model,label):
 c=next(c for c in C if c["model"]==model and c["label"]==label)
 n,lattice,key,G=geometry(periods)
 a,b=c["shape"]; edges,st=bond_shape(c);orients=[False,True] if a!=b else [False]
 cov=Counter();ucov=Counter();mucov=Counter()
 inv={k:v for v,k in lattice.items()}
 sign={e:1 for e in G}
 if boundary=="PA":
  assert periods[0][1]==periods[1][0]==0
  L,M=periods[0][0],periods[1][1]
  for e in G:
   (x,y),(u,v)=map(inv.get,e)
   if x==u and {y,v}=={0,M-1}:sign[e]=-1
 else:assert boundary=="P"
 for x,y in lattice:
  for swap in orients:
   def site(k):
    i,j=divmod(k,b)
    if swap:i,j=j,i
    return key(x+i,y+j)
   sites=[site(k) for k in range(a*b)]
   assert len(set(sites))==a*b
   # Verify the signed cluster hopping is locally gauge-equivalent to the
   # original open cluster (even for AP seams), independent of other bonds.
   gs={0:1}
   edges0=[(i,j,tuple(sorted((sites[i],sites[j]))),t) for i,j,t in edges]
   assert len({e for _,_,e,_ in edges0})==len(edges0)
   for _ in range(a*b):
    for i,j,e,t in edges0:
     assert e in G
     if i in gs:gs[j]=gs[i]*sign[e]
   assert len(gs)==a*b
   for i,j,e,t in edges0:
    assert gs[i]*gs[j]==sign[e]
    cov[e]+=c["w"][t]
   for i,v in enumerate(sites):
    if c["U"] is not None:ucov[v]+=c["U"][st[i]]
    mucov[v]+=c["mu"][st[i]]
 assert cov=={e:c["divisor"] for e in G}
 if c["U"] is not None:assert ucov=={v:8*c["divisor"] for v in inv}
 musum=sum(c["mu"][t] for t in st)*len(orients)
 assert mucov=={v:musum for v in inv}
 return len(orients),musum

# Exact non-interacting kinetic lower bound used only to decline weaker
# Hubbard cluster lines. Taylor cosine uses exact rational pi enclosure
# from Machin arctan alternating sums. Use cosine symmetry and Lipschitz 1.
def atan_bounds(q,m=36):
 a=sum(((-1)**k*F(1,(2*k+1)*q**(2*k+1)) for k in range(m)),F(0))
 b=a+(-1)**m*F(1,(2*m+1)*q**(2*m+1))
 return min(a,b),max(a,b)
a,b=atan_bounds(5); d,e=atan_bounds(239)
plo=16*a-4*e;phi=16*b-4*d
assert F(314159,100000)<plo<phi<F(314160,100000)
# Round the rigorously checked Machin interval outward to a compact rational.
plo,phi=F((plo*10**20).__floor__(),10**20),F(-(-phi*10**20).__floor__(),10**20)
@lru_cache(None)
def cos_upper(r):
 r=r%1
 r=min(r,1-r);x=r*(plo+phi)
 # 20 even Taylor terms from order 0..38; next term absolute remainder.
 t=sum(((-1)**k*x**(2*k)/factorial(2*k) for k in range(20)),F(0))
 err=x**40/factorial(40)+r*(phi-plo)
 return min(F(1),t+err)
@lru_cache(None)
def free_lower(L,M,AP,nu,nd):
 es=[-2*(cos_upper(F(i,L))+cos_upper(F(2*j+int(AP),2*M))) for i in range(L) for j in range(M)]
 es.sort()
 # Round outward to milli-micro unit to keep output compact.
 e=(sum(es[:nu])+sum(es[:nd]))/(L*M)
 return F((e*10**9).__floor__(),10**9)

def make_table(rows):
 out=[]
 for r in rows:
  model=r["id"].split("/")[0];params=r["params"];n=r["n"]
  if r["periods"] is None:
   out.append(dict(instance=r["id"],status="excluded_unconfirmed_geometry",sites=n,source=r["source"]));continue
  per=tuple(tuple(x) for x in r["periods"]);bd=r["boundary"]
  assert geometry(per)[0]==n
  if model=="Hubbard":
   assert set(params)=={"Nf","U"} and params["U"]==8
   up=down=params["Nf"];dens=F(up+down,n)
  else:
   assert params["t"]==1 and params["J"]==.4 and params["nn_term"] is True and set(params)=={"t","J","nn_term","N_up","N_dn"}
   up=params["N_up"];down=params["N_dn"];dens=F(n-up-down,n)
  scores={}
  for c in C:
   if model!=c["model"]:continue
   copies,musum=coverage(per,bd,model,c["label"])
   scores[c["label"]]=(copies*c["c"]+musum*dens)/c["divisor"]
  winner=max(scores,key=scores.get);low=scores[winner]
  status="ready"
  if model=="Hubbard":
   L,M=per[0][0],per[1][1];assert per[0][1]==per[1][0]==0
   free=free_lower(L,M,bd=="PA",up,down)
   if low<=free:status="excluded_weaker_than_free"
  else:
   free=F(-4,5)-F(12,5)*dens
   if low<=free:status="excluded_weaker_than_bond_count"
  # Keep exact/stochastic/projected comparator types explicit.
  listed=r["listed_variational"] or r["listed_best"]
  ref=F(str(listed["e"]))/n
  assert low<=ref,(r['id'],low,ref,scores)
  ex=r["listed_exact"]
  cal=r.get('listed_deterministic_exact') is not None or (ex is not None and ex['s'] is None)
  if status=="ready" and cal:status="calibration_exact_known"
  out.append(dict(instance=r["id"],status=status,sites=n,n_up=up,n_down=down,density=str(dens),boundary=bd,
   periods=json.dumps(per),winner=winner,lower_site=str(low),lower_site_decimal=float(low),lower_total=str(low*n),
   elementary_lower=str(free),listed_type=listed["b"],listed_site=float(ref),listed_sigma_site=None if listed["s"] is None else listed["s"]/n,
   gap_to_listed=float(ref-low),listed_exact_site=None if ex is None else ex["e"]/n,
   listed_deterministic_exact_site=None if r.get('listed_deterministic_exact') is None else r['listed_deterministic_exact']['e']/n,
   listed_exact_sigma_site=None if ex is None or ex["s"] is None else ex["s"]/n,
   score_lines=json.dumps({k:str(v) for k,v in scores.items()}),source=r["source"]))
 return out

if __name__=="__main__":
 path=Path(__file__).parent
 rows=json.loads((path/"inputs.json").read_text())
 out=make_table(rows)
 fields=list(dict.fromkeys(k for r in out for k in r))
 with (path/"bounds.csv").open("w",newline="") as f:
  w=csv.DictWriter(f,fieldnames=fields);w.writeheader();w.writerows(out)
 print(Counter(r["status"] for r in out))
 print(Counter(r.get("winner") for r in out if r["status"].startswith("ready")))

