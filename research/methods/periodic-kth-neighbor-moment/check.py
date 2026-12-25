"""All-dimension kth-nearest geometry controls and exact audited HEG cap transfers.
Proof analytic; finite fixtures below test indexing, ties, image conditions, and coefficients.
"""
from fractions import Fraction as F
from math import isqrt
from itertools import combinations,product
import gzip,json,hashlib,base64
import sympy as sp
from pathlib import Path
def req(b):
 if not b:raise RuntimeError('failed exact check')
def low(x,S=10**12):return F(x.numerator*S//x.denominator,S)
def up(x,S=10**12):return -low(-x,S)
def sqrtI(x,S=10**35):
 n=isqrt(x.numerator*S*S//x.denominator);return F(n,S),F(n+1,S)
def atan(x,n):
 p=sum((-1)**k*x**(2*k+1)/F(2*k+1)for k in range(n));q=p+(-1)**n*x**(2*n+1)/F(2*n+1)
 return min(p,q),max(p,q)
a,b=atan(F(1,5),45);c,d=atan(F(1,239),24);pi0,pi1=16*a-4*d,16*b-4*c
s20,s21=sqrtI(F(2));s30,s31=sqrtI(F(3))
def pow2half(d):
 return (F(2)**(d//2),F(2)**(d//2)) if d%2==0 else (2**(d//2)*s20,2**(d//2)*s21)
def Md(d): # upward directed min of disjoint and weighted Blichfeldt bounds
 return min(F(2**d),F(d+2,2)*pow2half(d)[1])
def Rpow(x,d):
 if d%2==0:return x**(d//2)
 return x**(d//2)*sqrtI(x)[1] if x else F(0)
DROWS=[]
expected=[F(2),F(4),5*s21,F(12),14*s21]
for d in range(1,6):
 lo,hi=pow2half(d);lo*=F(d+2,2);hi*=F(d+2,2)
 # dimensionless exact comparison; integral normalized coefficient inverse.
 req(Md(d)==expected[d-1])
 req((hi<2**d)==(d>=3) and (lo>2**d)==(d==1))
 for m in [1,2,3,4,5]:
  v=m*Md(d);DROWS.append(dict(d=d,m=m,moment_upper=str(v)))
 print('dimension',d,'Blichfeldt',float(hi),'disjoint',2**d,'selected',float(Md(d)))
# Exact rational periodic orthogonal fixtures in d=1..5.
# Includes duplicated labels, equal distance ties, across-seam nearest neighbors.
def torus2(a,b,L):
 return sum(min(abs(u-v),L-abs(u-v))**2 for u,v in zip(a,b))
def distance_to_image2(a,x,L):
 return torus2(a,x,L)
def fixture(d,case):
 L=F(12);R=F(4)
 pts=[]
 for i in range(10):
  p=tuple(F(((i+case)*(k+3)*5 + i*i*(k+1)+3*case)%36,3) for k in range(d));pts.append(p)
 pts[1]=pts[0] # exact duplicates, radius zero when m=1
 pts[2]=tuple(F(1,3) if k==0 else F(0)for k in range(d))
 pts[3]=tuple(L-F(1,3) if k==0 else F(0)for k in range(d))
 pts[4]=tuple(0 for _ in range(d));pts[5]=tuple(F(1) if k==0 else F(0) for k in range(d))
 pts[6]=tuple(L-F(1) if k==0 else F(0) for k in range(d))
 # ensure image separation: 2R<L, finite graph mth distance uses distinct labels and strict conflicts.
 req(2*R<L)
 N=len(pts);dist=[[torus2(p,q,L) for q in pts]for p in pts]
 checks=0
 for m in range(1,6):
  rad=[min(R*R,sorted(dist[i][j] for j in range(N) if j!=i)[m-1]) for i in range(N)]
  ix=sorted(range(N),key=lambda i:(-rad[i],i));colors={}
  def edge(i,j):return dist[i][j]<max(rad[i],rad[j])
  for k,i in enumerate(ix):
   later=[j for j in ix[k+1:] if edge(i,j)]
   req(all(dist[i][j]<rad[i] for j in later) and len(later)<=m-1)
  for i in reversed(ix):
   used={colors[j] for j in colors if edge(i,j)}
   colors[i]=next(t for t in range(m) if t not in used)
  req(all(not edge(i,j) or colors[i]!=colors[j] for i,j in combinations(range(N),2)))
  # Actual periodic unit-cell integral bound with unscaled box volume L^d.
  # v_d exact pi factors; use outward coefficient only.
  vol={1:F(2),2:pi1,3:4*pi1/3,4:pi1*pi1/2,5:8*pi1*pi1/15}[d]
  rvol=vol*sum(Rpow(r,d) for r in rad)/L**d
  req(rvol<=m*Md(d))
  # Check exact gauge pointwise on a deterministic query set incl across seam.
  # Since R<L/2, for every active tag unique nearest image, computed by minimum image.
  for k in range(19):
   X=tuple(F((7*k+5*j+case)%36,3) for j in range(d))
   g=[max(0,1-2*distance_to_image2(p,X,L)/r) if r else F(0) for p,r in zip(pts,rad)]
   req(all(sum(g[i] for i in range(N) if colors[i]==c)<=1 for c in range(m)))
   req(sum(g)<=m);checks+=1
 return checks
n=sum(fixture(d,c)for d in range(1,6) for c in [0,1,2]);print('exact periodic duplicate/tie/seam gauge fixture checks',n)
# Arbitrary short-period all-lift control: R exceeds half period and self copies can enter.
# At each query, finite active graph colored, no periodic coloring assumption.
def short_lift(d):
 L=F(3);R=F(4)
 pts=[tuple(0 for _ in range(d)), tuple(F(1,2) for _ in range(d)), tuple(F(5,2) for _ in range(d)),tuple(0 for _ in range(d))]
 shifts=list(product(range(-2,3),repeat=d)); req(F(2)*L>R)
 clouds=[(i,z,tuple(p[k]+L*z[k] for k in range(d))) for i,p in enumerate(pts) for z in shifts]
 def d2(a,b):return sum((x-y)**2 for x,y in zip(a,b))
 count=0
 for m in range(1,6):
  radius=[]
  for i,p in enumerate(pts):
   vals=sorted(d2(p,q) for j,z,q in clouds if not(i==j and not any(z)))
   radius.append(min(R*R,vals[m-1]))
  for k in range(9):
   x=tuple(F((k+2*j)%9,3) for j in range(d))
   active=[(i,z,q,radius[i],1-2*d2(q,x)/radius[i]) for i,z,q in clouds if radius[i]>0 and 2*d2(q,x)<radius[i]]
   active.sort(key=lambda a:(-a[3],a[0],a[1])); cs={}
   def edge(i,j):return d2(active[i][2],active[j][2])<max(active[i][3],active[j][3])
   req(all(sum(edge(i,j) for j in range(i+1,len(active)))<=m-1 for i in range(len(active))))
   for i in reversed(range(len(active))):
    used={cs[j] for j in cs if edge(i,j)};cs[i]=next(c for c in range(m) if c not in used)
   req(all(sum(active[i][4] for i in cs if cs[i]==c)<=1 for c in range(m)))
   req(sum(a[4] for a in active)<=m)
   covers=[(i,z,q) for i,z,q in clouds if 4*d2(q,x)<radius[i]]
   req(len(covers)<=m)
   count+=1
 return count
print('short period all-lift/self-image exact gauge and disjoint tests',sum(short_lift(d) for d in (1,2,3)))
# Exact audited predecessor data (no new numerical energy anchor).
P=Path('../qmbl_heg_airr_independent/frozen.json.gz').read_bytes()
req(hashlib.sha256(P).hexdigest()=='0cbd865804e6b48836e6d8fd0e914c59fd4fe34aa08146073ee279ed68e6c5a0')
P=json.loads(gzip.decompress(P))
z=Path('../qmbl_luo_airr_independent/luofinal.txt').read_text().split(); B=base64.b64decode(z[-1])
req(hashlib.sha256(B).hexdigest()=='309d2ed07a99c63679fca475203f8aa67f3d5308fdb52124958621be595446b8')
Q=json.loads(gzip.decompress(B))
# Read already independently verified actual geometry metadata for held-out IDs.
Ameta={x['id']:x for x in json.load(open('../qmbl_heg_radial_smear_independent/source_independent.json'))}
Braw=json.load(open('../qmbl_luo_airr_independent/independent_metadata.json'))
# Bmetadata may be keyed by ID, source-specific minimal fields.
if isinstance(Braw,dict):Bmeta={x['id']:x for x in Braw['rows']}
else:Bmeta={x['id']:x for x in Braw}
# Printed storage source and cap lineage; simulation cell shortest period^d reference units.
def minperiodlo(d,g,N):
 if d==2:
  return pi0*N if g=='square' else 2*pi0*N/s31
 if g=='sc':return F(4,3)*pi0*N
 if g=='bcc':return pi0*N*s30
 if g=='fcc':return 8*pi0*N/(3*s21)
 if g=='rect-3x3x2':return 16*pi0*N/27
 raise ValueError(g)
# Independently reconstruct normalized shortest vectors from conventional primitive direct Gram.
# Positive eigenvalue lower bound proves no omitted vector outside [-2,2]^d.
geom={
 'square':([[1,0],[0,1]],F(1),F(1),F(1)),
 'triangular':([[1,F(1,2)],[F(1,2),1]],F(1,2),F(1),F(3,4)),
 'sc':([[1,0,0],[0,1,0],[0,0,1]],F(1),F(1),F(1)),
 'bcc':([[F(3,4),F(-1,4),F(-1,4)],[F(-1,4),F(3,4),F(-1,4)],[F(-1,4),F(-1,4),F(3,4)]],F(1,4),F(3,4),F(1,4)),
 'fcc':([[F(1,2),F(1,4),F(1,4)],[F(1,4),F(1,2),F(1,4)],[F(1,4),F(1,4),F(1,2)]],F(1,4),F(1,2),F(1,16)),
 'rect-3x3x2':([[9,0,0],[0,9,0],[0,0,4]],F(4),F(4),F(324))}
for g,(G,eig,qmin,detG) in geom.items():
 d=len(G);mat=sp.Matrix(G)
 req(F(mat.det())==detG and all(F(v)>=eig for v in mat.eigenvals()))
 q=min(sum(G[i][j]*n[i]*n[j] for i in range(d) for j in range(d)) for n in product(range(-2,3),repeat=d) if any(n))
 req(q==qmin and 9*eig>qmin)
print('six exact primitive Gram shortest periods and omission bounds checked')
# Established congruent-packing comparator (Thue circle / Hales Kepler), not a premise for moment theorem.
def Kd(d):return 2*pi1/s30 if d==2 else 8*pi1/(3*s20)
def bounds(d,m,alpha,R,B):
 # core-free tag fraction with kth distance <= R
 W=max(0,low((R**d*(1-B)-m*Md(d))/(R**d-alpha**d)))
 simple=max(0,low(1-B-m*Md(d)/R**d))
 packing=max(0,low(1-B-m*Kd(d)/R**d))
 req(W>=simple or simple==0)
 return dict(moment=str(W),markov=str(simple),congruent=str(packing))
FOCUS=['HEG2D/square_113_P_113_0_75','HEG2D/triangular_91_P_91_0_40',
       'HEG3D/sc_54_P_27_27_100','HEG3D/bcc_64_P_32_32_100',
       'HEG3D/fcc_130_P_65_65_100','HEG3D/rect-3x3x2_36_P_18_18_100']
held=[]
for id in FOCUS:
 d=int(id[3]);key=id.split('/')[1].split('_');g,N=key[0],int(key[1]);r=next(x for x in (P['finite'] if d==2 else Q['rows']) if x['id']==id)
 meta=(Ameta if d==2 else Bmeta)[id]
 # source pin equality with prior audit records; independent metadata shape if available.
 req((meta.get('pin') or meta.get('sha'))==r['sha'])
 per=low(minperiodlo(d,g,N))
 for alpha in [F(1,2),F(1)]:
  B=min(1,F(next(v['cap'] for v in r['caps' if d==2 else 'real'] if F(v['b'])==alpha)))
  for R in [F(2),F(5,2),F(3)]:
   for m in [1,2]:
    row=dict(id=id,sha=r['sha'],alpha=str(alpha),R=str(R),m=m,core=str(B),shortest_period_power_lower=str(per))
    if per<=(2*R)**d:row['result']='period condition not certified';held.append(row);continue
    row.update(bounds(d,m,alpha,R,B));held.append(row)
 print('held-out',id,'period^d lower',float(per),'source',r['sha'])
# Same fixed-radius actual geometry controls do not claim novel bounds vs stronger packing.
for d in (2,3):
 b=F(next(v['cap']for v in (P['asymptotic']if d==2 else Q['tdl'][-1]['real'])if F(v['b'])==1))
 for R in (F(2),F(5,2),F(3)):
  for m in (1,2,3):
   held.append(dict(id=f'{d}D iterated dilute',alpha='1',R=str(R),m=m,core=str(b),**bounds(d,m,F(1),R,b)))
# Verify uniform nearest m=1 controls reproduce/equal or strengthen older audited 312 variable-radius rows.
older=json.load(open('../qmbl_heg3d_nearest_independent/frozen.json'))['rows']
for z in older:
 a,r,b=F(z['alpha']),F(z['R']),F(z['B'])
 req(F(bounds(3,1,a,r,b)['moment'])>=F(z['var']))
print('all312 prior 3D nearest moment endpoints remain valid (not counted as new)')
# New shared-reserve illustration from older AIRR narrow shell (compare latest stronger audited first-shell).
c,g=P['shells'][3:5];alpha=F(c['hi']);l=F(g['lo']);u=F(g['hi']);wc=F(c['wlo']);wg=F(g['wlo'])
req(0<alpha<l<u and wc>0 and wg>0)
slack=2*(F('1.106103248757836')-F('1.106102586708'));den=u*u-alpha*alpha
# x=P(core), y=P(no core, D_m in gap), disjoint events; positive count terms share reserve.
# E D_m²≤4m implies p >= (u²-4m-u²x-(u²-l²)y)/den.
common_penalty=slack*max(u*u/wc,(u*u-l*l)/wg)
latest={1:F('.935641131775'),2:F('.917706014574'),3:F('.883134734688'),4:F('.782343411766'),5:F('.256695088209')}
ann=[]
for m in range(1,6):
 proof=max(0,low((u*u-4*m-common_penalty)/den))
 separate=max(0,low((u*u-4*m-u*u*F(c['cap'])-(u*u-l*l)*F(g['cap']))/den))
 req(proof>=separate and proof<=latest[m])
 ann.append(dict(m=m,interval=[str(alpha),str(l)],gap=[str(l),str(u)],shared=str(proof),separate=str(separate),latest_stronger=str(latest[m]),nonwin=True))
 print('2D old AIRR alternate narrow annulus m',m,float(proof),'latest joint geometry stronger',float(latest[m]))
out={'constants':DROWS,'finite_and_dilute_controls':held,'AIRR_shared_annulus_alternate':ann}
Path('results.json').write_text(json.dumps(out,indent=2)+'\n')
print('RESULTS',len(held),'held-out finite/dilute checks incl period/nonwins,',len(ann),'annulus controls')
