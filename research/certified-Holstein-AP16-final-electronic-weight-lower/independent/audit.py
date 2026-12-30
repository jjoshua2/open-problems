from fractions import Fraction as F
from itertools import combinations
from math import lcm,comb,isqrt
from collections import Counter
import json,hashlib
from pathlib import Path
source=json.loads(Path('../ap16_coherent_qfinal_author/source-AP16.json').read_text())
assert source['instance_id']=='Holstein/chain_16_A_f8_w1_g1.5'
N=16; ALL=(1<<N)-1
masks=[sum(1<<j for j in occ) for occ in combinations(range(N),8)]
masks.sort();assert len(masks)==comb(16,8)==12870
maskset=set(masks)
def mapped(s,p):
 return sum(((s>>i)&1)<<j for i,j in enumerate(p))
perms=[tuple((r+eps*i)%N for i in range(N)) for eps in (-1,1) for r in range(N)]
assert len(set(perms))==32
def orb(s):
 o={mapped(s,p) for p in perms}
 return o|{v^ALL for v in o}
canon={};mult={}
for s in masks:
 if s in canon:continue
 o=orb(s);assert s==min(o) and o<=maskset and not any(v in canon for v in o)
 for v in o:canon[v]=s
 mult[s]=len(o)
assert len(canon)==12870 and len(mult)==257 and sum(mult.values())==12870
# Actual physical signed CAR, either direction for each unlike adjacent edge.
def hop(s,i,j):
 assert s>>i&1 and not s>>j&1
 sign=(-1)**((s&((1<<i)-1)).bit_count())
 t=s^(1<<i)
 sign*=(-1)**((t&((1<<j)-1)).bit_count())
 t|=1<<j
 twist=-1 if {i,j}=={0,15} else 1
 return t,-twist*sign
graph={}
dircount=0
for s in masks:
 row=[]
 for i in range(N):
  j=(i+1)%N
  a,b=(s>>i)&1,(s>>j)&1
  if a==b:continue
  t,val=hop(s,i,j) if a else hop(s,j,i)
  assert val==-1 and t in maskset
  row.append((i,t));dircount+=1
 assert len({t for i,t in row})==len(row)
 graph[s]=row
assert dircount==109824==16*2*comb(14,7)
for s,row in graph.items():
 for i,t in row:assert (i,s) in graph[t]
 # complete graph covariance for all 64 transforms, using literal destination masks and edge index.
 for p in perms:
  sm=mapped(s,p); ss=sm^ALL
  dest={(min(p[i],p[(i+1)%N]) if {p[i],p[(i+1)%N]}!={0,15} else 15,mapped(t,p)) for i,t in row}
  assert dest==set(graph[sm])
  assert {(j,v^ALL) for j,v in dest}==set(graph[ss])
assert all(canon[s]==canon[s^ALL] for s in masks)
with open('census.tsv','w') as f:
 for s in masks:print(s,canon[s],len(graph[s]),','.join(f'{i}:{t}' for i,t in graph[s]),sep='\t',file=f)
# Proposal graph receipt is an input/structure check, not a rerun.
rid={r:i for i,r in enumerate(sorted(mult))}
expected=''.join('\t'.join(map(str,(r,mult[r],*[rid[canon[dict(graph[r])[i]]] if i in dict(graph[r]) else -1 for i in range(16)])))+'\n' for r in sorted(mult))
assert expected==Path('../ap16_coherent_qfinal_author/graph.tsv').read_text()
Path('graph.tsv').write_text(expected)
# Every literal periodic pair sign, including unlike and like bonds.
pair_signs={s:tuple((1 if ((s>>i)&1)==((s>>((i+1)%16))&1) else -1) for i in range(16)) for s in masks}
assert sum(map(len,pair_signs.values()))==205920
for s,signs in pair_signs.items():
 assert signs==pair_signs[s^ALL] and all((v==-1)==(i in dict(graph[s])) for i,v in enumerate(signs))
with open('bond-signs.tsv','w') as out:
 for s,ss in pair_signs.items():print(s,*ss,sep='\t',file=out)
print('literal correlation signs',sum(map(len,pair_signs.values())),'representatives',16*len(mult),flush=True)
print('full masks' ,len(masks),'reps',len(mult),'edges',dircount,'complete covariance 64 transforms per mask',flush=True)
q={}
for line in Path('../ap16_coherent_qfinal_author/q.tsv').read_text().splitlines():
 s,w=map(int,line.split());assert s not in q and s in mult and 0<w<=10**12;q[s]=w
assert set(q)==set(mult) and max(q.values())==10**12
CAND=Path('../ap16_coherent_qfinal_author/shape.json')
cand=json.loads(CAND.read_text());alpha,delta,gg=map(F,[cand['alpha'],cand['delta'],cand['g']])
assert cand['round']==24 and cand['q_sha']=='a79e2521af6dad2eeb4972eeb789804cb150026d4bc4e69459daf04d9551b7c7' and cand['denominator']==2**32
assert [int(t*2**32) for t in (alpha,delta,gg)]==cand['numerators'] and all(t*2**32==int(t*2**32) for t in (alpha,delta,gg))
assert (alpha,delta,gg)==(F(99308547,1073741824),F(0),F(38625393,1073741824))
# β=4 atanh(3/67); exact series lower and strict geometric upper.
a=F(3,67);terms=[4*a**(2*j+1)/ (2*j+1) for j in range(12)]
blo=sum(terms);bhi=blo+4*a**25/(25*(1-a*a));assert 0<blo<bhi<F(1,4)
# Grid k=-4…4; upper unary at k, coefficient (1-x) nonnegative.
ks=list(range(-8,9));x={k:F(k,8) for k in ks}
u0={k:bhi*(1-x[k])+F(9,16)*x[k] for k in ks}
ua={k:2*x[k]-2*x[k]**2 for k in ks}
u={k:u0[k]+alpha*ua[k] for k in ks}
B=10**40
rootz=isqrt((32*B*B)//35)
lo,hi=F(rootz,B),F(rootz+1,B)
assert lo*lo<F(32,35)<hi*hi
flo={};f={}
for j in range(-16,17):
 m,r=divmod(j,2);fac=F(35,32)**(-m)
 flo[j]=fac*(lo if r else 1);f[j]=fac*(hi if r else 1)
 actualsq=F(35,32)**(-j)
 assert flo[j]>0 and flo[j]**2<=actualsq<=f[j]**2
 if r:assert flo[j]**2<actualsq<f[j]**2
 else:assert flo[j]**2==actualsq==f[j]**2
assert len(f)==33
d0={(k,l):x[k]+x[l]-2*x[k]*x[l] for k in ks for l in ks}
g={p:delta*v for p,v in d0.items()}
assert len(g)==289
gamma=F(-1,32)
# Structural exact local-cell curvature, alternate interval product computation.
from itertools import product
import re
table=json.load(open('../ap16_coherent_qfinal_design/curvature.json'))
def mulrange(*ints):
 vals=[F(1)]
 for z in ints:vals=[a*b for a,b in product(vals,z)]
 return min(vals),max(vals)
def bounds(k):
 a,b=F(k,8),F(k+1,8)
 lo=F(0) if a<=0<=b else min(a*a,b*b);hi=max(a*a,b*b)
 h=(lo-lo*lo/2,hi-hi*hi/2)
 d=mulrange((2*a,2*b),(1-b,1-a),(1-hi,1-lo));d=(max(d[0],F(-8,5)),min(d[1],F(1,2)))
 h2=(2-6*hi,2-6*lo)
 pts=[a,b]+([F(1,4)] if a<=F(1,4)<=b else [])
 d2=[24*x*x-12*x-4 for x in pts]
 return h,d,h2,(min(d2),max(d2))
cells={};curv={}
for k,l in product(range(-8,8),repeat=2):
 a,b=bounds(k),bounds(l)
 U=lambda a,b:mulrange(a[3],b[0])[1]+mulrange(a[2],b[1])[1]
 Kx,Ky=max(U(a,b),F(0))/32,max(U(b,a),F(0))/32;c=(Kx+Ky)/512
 assert all(type(t)==F for t in (Kx,Ky,c))
 raw=table['cell'][f'{k},{l}'];assert all(re.fullmatch(r'-?\d+(?:/\d+)?',t) for t in raw)
 assert [Kx,Ky,c]==list(map(F,raw)) and 0<=Kx<=F(7,10) and 0<=Ky<=F(7,10)
 cells[k,l]=c;curv[f'{k},{l}']=[str(Kx),str(Ky),str(c)]
vertex={}
for k,l in product(ks,repeat=2):
 vertex[k,l]=max(cells[a,b] for a,b in product((k-1,k),(l-1,l)) if (a,b) in cells)
 raw=table['vertex'][f'{k},{l}'];assert re.fullmatch(r'-?\d+(?:/\d+)?',raw) and vertex[k,l]==F(raw)
assert len(cells)==256 and len(vertex)==289 and len(table['cell'])==256 and len(table['vertex'])==289
assert all(min(vertex[k+di,l+dj] for di,dj in product((0,1),repeat=2))>=c for (k,l),c in cells.items())
assert max(vertex.values())*16<=F(7,160) and max(vertex.values())*16==F(79,2048)
out=dict(cell=curv,vertex={f'{k},{l}':str(v) for (k,l),v in vertex.items()},global_max_bound='7/160')
assert out==table
Path('curvature.json').write_text(json.dumps(out,indent=2)+'\n')
hh=lambda t:t*t-t**4/2
dd=lambda t:2*t*(1-t)*(1-t*t)
r0={(k,l):-(dd(x[k])*hh(x[l])+dd(x[l])*hh(x[k]))+32*vertex[k,l] for k,l in product(ks,repeat=2)}
quart={p:gg*v for p,v in r0.items()}
assert len(quart)==289
print('all256 exact cells and289 corrections, alpha-only penalty',flush=True)
D=lcm(*(v.denominator for v in list(u.values())+list(f.values())+list(g.values())+list(quart.values())+[alpha/8]))
AE=int(D*alpha/8);assert F(AE,D)==alpha/8
rp={kl:int(D*v) for kl,v in quart.items()};assert all(F(rp[kl],D)==v for kl,v in quart.items())
au={k:int(D*v) for k,v in u.items()};ep={j:int(D*v) for j,v in f.items()}
assert all(F(au[k],D)==u[k] for k in ks) and all(F(ep[j],D)==f[j] for j in f)
gp={kl:int(D*v) for kl,v in g.items()};assert all(F(gp[kl],D)==v for kl,v in g.items())

# Independent suffix elimination. First vertex fixed; eliminate its predecessor chain backward.
def affine(s,labels):
 b0=sum(u0[k] for k in labels);ba=sum(ua[k] for k in labels)+F(1,8);bd=bg=F(0)
 e=dict(graph[s])
 for i,k in enumerate(labels):
  l=labels[(i+1)%16]
  bd+=pair_signs[s][i]*d0[k,l];bg+=r0[k,l]
  if i in e:b0+=F(q[canon[e[i]]],q[s])*f[k+l]
 return b0,ba,bd,bg
rows=[];worst=None
for s,w in sorted(q.items()):
 e={i:q[canon[t]] for i,t in graph[s]}
 def edge(i,k,l):return ep[k+l]*e.get(i,0)+w*(pair_signs[s][i]*gp[k,l]+rp[k,l])
 U={k:au[k]*w for k in ks};best=None
 for k0 in ks:
  back={k:(U[k]+edge(15,k,k0),(k,)) for k in ks}
  for i in range(14,0,-1):
   nxt={}
   for k in ks:
    # ks ordered; max-value ties use lexicographically smallest suffix.
    v,tail=max(((U[k]+edge(i,k,l)+back[l][0],back[l][1]) for l in ks),key=lambda z:(z[0],tuple(-x for x in z[1])))
    nxt[k]=(v,(k,)+tail)
   back=nxt
  t=max(((U[k0]+edge(0,k0,k)+back[k][0],(k0,)+back[k][1]) for k in ks),key=lambda z:(z[0],tuple(-x for x in z[1])))
  if best is None or t[0]>best[0] or (t[0]==best[0] and t[1]<best[1]):best=t
 value,labels=best;assert len(labels)==16
 assert value==sum(U[k] for k in labels)+sum(edge(i,labels[i],labels[(i+1)%N]) for i in range(N))
 value+=AE*w
 ratio=F(value,D*w)
 a0,aa,ad,ag=affine(s,labels);assert ratio==a0+alpha*aa+delta*ad+gg*ag
 rows.append((s,mult[s],w,value,str(ratio),','.join(map(str,labels)),*[str(v) for v in (a0,aa,ad,ag)]))
 if worst is None or ratio>worst[0] or (ratio==worst[0] and (s,labels)<worst[1:]):worst=(ratio,s,labels)
# Concave interpolation penalty 2α product ≤2αh²/4 per coordinate.
h=F(1,8);penalty=16*2*alpha*h*h/4;assert penalty==alpha/8
rho=worst[0];L=-9-rho
z=L*10**6;bound=F(z.numerator//z.denominator,10**6)
assert bound<=L<bound+F(1,10**6)
with open('rows.tsv','w') as out:
 for r in rows:print(*r,sep='\t',file=out)
res=dict(sqrt_B=str(B),sqrt_z=str(rootz),sqrt_lower=str(lo),sqrt_upper=str(hi),edge_lower={str(k):str(v) for k,v in flo.items()},edge_upper={str(k):str(v) for k,v in f.items()},n_masks=len(masks),n_reps=len(mult),directed_edges=dircount,beta_lower=str(blo),beta_upper=str(bhi),scale=str(D),unary={str(k):str(v) for k,v in au.items()},edge={str(k):str(v) for k,v in ep.items()},grid_max=str(worst[0]),max_rep=worst[1],max_labels=worst[2],pair={f"{k},{l}":str(v) for (k,l),v in gp.items()},quartic={f"{k},{l}":str(v) for (k,l),v in rp.items()},interpolation_included=str(penalty),rho=str(rho),unrounded_lower=str(L),directed_lower=str(bound),display=f'{float(bound):.6f}',primary=bound>=F('-23.35'),secondary=bound>F('-23.385848'))
Path('independent-result.json').write_text(json.dumps(res,indent=2)+'\n')
# Independent rational base factors for iteration-receipt validation.
base=dict(beta_lower=str(blo),beta_upper=str(bhi),sqrt_B=str(B),sqrt_z=str(rootz),sqrt_lower=str(lo),sqrt_upper=str(hi),p_lower=[str(flo[j]) for j in range(-16,17)],p_upper=[str(f[j]) for j in range(-16,17)],unary0=[str(u0[k]) for k in ks],unary_alpha=[str(ua[k]) for k in ks],delta=[[str(d0[k,l]) for l in ks] for k in ks],g=[[str(r0[k,l]) for l in ks] for k in ks],alpha_interpolation='1/8')
Path('base-factors.json').write_text(json.dumps(base,indent=2)+'\n')
print('independent directed lower' ,res['display'],'primary',res['primary'],'secondary',res['secondary'],'rep',worst[1],flush=True)

from math import isfinite
A=Path('../ap16_coherent_qfinal_author')
def exact_native(path):
 out={}
 for line in path.read_text().splitlines():
  s,z=line.split();v=float(z);assert isfinite(v) and 0<v<=1 and int(s) not in out;out[int(s)]=v
 return out
native=exact_native(A/'native.tsv');assert set(native)==set(q) and max(native.values())==1
for s0,w in native.items():
 n,d=w.as_integer_ratio();num=n*10**12;k,r=divmod(num,d)
 if 2*r>=d:k+=1
 assert k==q[s0] and k>0
it=[line.split() for line in (A/'iterations.tsv').read_text().splitlines()];assert len(it)==80
for n,row in enumerate(it,1):
 assert int(row[0])==n and len(row)==4
 norm,mn,mx=map(float,row[1:]);assert isfinite(norm) and norm>0 and isfinite(mn) and 0<mn<=1 and mx==1
assert float(it[-1][2])==min(native.values()) and float(it[-1][3])==max(native.values())
assert (A/'seed-q.tsv').read_bytes()==Path('../ap16_coherent_joint_author/q.tsv').read_bytes()
assert (A/'proposal-unary.tsv').read_text()==''.join(f'{k}\t{float(u[k]):.17g}\n' for k in ks)
assert (A/'proposal-edges.tsv').read_text()==''.join(f'{k}\t{float(f[k]):.17g}\n' for k in range(-16,17))
assert (A/'proposal-pairs.tsv').read_text()==''.join(f'{k}\t{l}\t{float(quart[k,l]):.17g}\n' for k in ks for l in ks)
assert (A/'proposal-shift.tsv').read_text()==f'{float(32+alpha/8):.17g}\n'
# Fixed source code static check. No replay of numeric optimizer.
cpp=(A/'proposal.cpp').read_text()
assert 'for(int step=1;step<=80;step++)' in cpp and 'w.swap(nw)' in cpp and 'x/=norm' in cpp and 'nw[r]=shift*w[r]+best' in cpp
print('80 fixed receipt rows and seed, final exact binary64 ties-away, frozen directed table floats and static synchronous code verified; no proposal rerun')
