"""Exact N4 complex proper Gaussian oscillator comparator; generic/source admission only until explicit authorization."""
from fractions import Fraction as Q
from itertools import product,permutations
from math import factorial,gcd,lcm,prod
from collections import Counter
from functools import reduce,lru_cache
import time,os,resource,json,hashlib,sys
from pathlib import Path
from intervals import *
START=int(os.environ['HARD_START']);DUE=int(os.environ['HARD_DEADLINE'])
D=110592;M0=(55296,18432,9216,0,0,0);DET0=prod(M0[:3])
def req(x,m):
 if not x:raise ValueError(m)
def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def blob(p):
 b=Path(p).read_bytes();return hashlib.sha1(f'blob {len(b)}\0'.encode()+b).hexdigest()
def scratch():
 return sum(p.stat().st_size for d in Path('.').iterdir() if d.name!='INDEX' for p in ([d] if d.is_file() else d.rglob('*')) if p.is_file())
def guard(extra=0):
 req(time.time()<DUE-10 and resource.getrusage(resource.RUSAGE_SELF).ru_maxrss<1024*1024 and scratch()+extra<128*2**20,'resources')
def save(p,o):
 req(not Path(p).exists(),'immutable output');raw=(json.dumps(o,default=str,separators=(',',':'),sort_keys=True)+'\n').encode();guard(len(raw));Path(p).write_bytes(raw);guard()
def source():
 req(sha('DESIGN/DESIGN.md')=='606c794dcfd5094db467468b1248bf5e9ad5cba8d8d71638c8bda38e44ea2c3c','design')
 req(sha('DESIGN/FINAL.sha256')=='5555cd3cddd61961008d1c8d3c2855a3708ebbbdd66df0e69f2c9e2fb8d0be8e','manifest')
 req(sha('REPLAY-DESIGN/DESIGN.md')=='eadacfce0a3624f471f616c9f2eeba960c06f753437efb779e38953d22b13a74' and sha('REPLAY-DESIGN/INDEPENDENT.md')=='7fd8cfc393c265749f2223355594984fe6d73eb8d69e266887082bcece9bf2df','new design review')
 req(sha('ORIGINAL-STOP/FINAL.sha256')=='d547b8ef657d6afdc07133faddde67238a731a523460fe533cc02223257e2035' and sha('ORIGINAL-STOP/TERMINAL.json')=='c97a4ed0e9aa8dc58e2985b590e18dea092d700778f8db07431ee80fedb7599e','prior stop')
 req(sha('AUDIT.json')=='31ed39466838868f2f44bb7e3f07c3b4c4c6eadf86eb297380ad25f7c73a879d','audit')
 a=json.load(open('AUDIT.json'));req(a['head']=='fa0e97d2e4d6c4f59e2e0edf80538fcf612ceb72' and not a['issues'],'actual audit')
 req(Path('ACTUAL-INDEX.txt').read_text().splitlines()==['fa0e97d2e4d6c4f59e2e0edf80538fcf612ceb72','39dd9b959e8cdf8d7d9c5bee687bbb031d57d523'],'index')
 req(blob('CLAIM.md')=='1f6fe9c6cd80522a54588890564dc0594df6ec2e','claim')
 req(blob('ACTUAL-SOURCE.json')=='d48f26710805c00d7bc0c21ed1c2e00cc5f6b262','source')
 req(Path('ACTUAL-SOURCE.json').read_bytes()==Path('DESIGN/official-main.json').read_bytes()==Path('DESIGN/official-pin.json').read_bytes(),'source byte equality')
 s=json.load(open('ACTUAL-SOURCE.json'),parse_float=Q);req(s['instance_id']=='QDot2D/harmonic_4_O_3_1_w0.28' and s['params']=={'omega':Q(7,25),'N_up':3,'N_dn':1},'literal model')
 for p in Path('DESIGN/sources').iterdir():req(blob(p)==p.name,'prior proof '+p.name)
def tuples(q):return [(i,j,q-i-j) for i in range(q+1) for j in range(q-i+1)]
# Generic recurrence plan, all parity-relevant output keys and full dependency closure through degree14.
def plan_keys():
 indices={};deps=[];keys=[];out=[]
 for q in range(8):
  for a in tuples(q):
   for b in tuples(q):
    k=a+b;i=len(keys);indices[k]=i;keys.append(k)
    if q:
     m=next(j for j,v in enumerate(a) if v);aa=list(a);aa[m]-=1
     row=[]
     for j,v in enumerate(b):
      if v:
       bb=list(b);bb[j]-=1
       row.append((indices[tuple(aa+bb)],3*m+j,v))
     deps.append(tuple(row))
    else:deps.append(())
    if (a[0]+b[0])%2==0:out.append((i,q,k))
 req(len(out)==1476,'generic parity key count')
 return keys,deps,out
def adj(M):
 a,b,c,x,y,z=M
 A=b*c-z*z;B=a*c-y*y;C=a*b-x*x;X=y*z-x*c;Y=x*z-b*y;Z=x*y-a*z
 det=a*A+x*X+y*Y
 req(a>0 and C>0 and det>0,'PD 3x3')
 return det,(A,X,Y,X,B,Z,Y,Z,C)
def update(M,v,h):
 a,b,c,x,y,z=M;i,j,k=v;return (a+h*i*i,b+h*j*j,c+h*k*k,x+h*i*j,y+h*i*k,z+h*j*k)
def wick_values(M,deps):
 det,ad=adj(M);co=[D*v for v in ad];W=[1]*len(deps)
 for i,row in enumerate(deps[1:],1):
  W[i]=sum(W[j]*co[k]*m for j,k,m in row)
 return det,W
def moment_bank(mp,denweight,plan):
 keys,deps,out=plan;n=len(out);lo=[0]*n;hi=[0]*n
 for idx,(M,w) in enumerate(mp.items()):
  if idx%64==0:guard()
  det,W=wick_values(M,deps);den=[det**(q+1) for q in range(8)];c=DET0*w*S
  for j,(i,q,k) in enumerate(out):
   num=c*W[i];v,rem=divmod(num,den[q]);lo[j]+=v;hi[j]+=v+bool(rem)
 return {k:(lo[j]//denweight,ceil(hi[j],denweight)) for j,(i,q,k) in enumerate(out)}
def moment_exact_base(plan):
 keys,deps,out=plan;det,W=wick_values(M0,deps)
 return {k:Q(DET0*W[i],det**(q+1)) for i,q,k in out}
def prodpoly(p,q):
 # conjugate left => swap hol/anti. All coefficients are real integers in complex creator chart.
 g={}
 for u,x in p.items():
  a=u[3:]+u[:3]
  for b,y in q.items():
   k=(a[0]+b[0],a[1]+b[1],a[2]+b[2],a[3]+b[3],a[4]+b[4],a[5]+b[5])
   g[k]=g.get(k,0)+x*y
 return {k:v for k,v in g.items() if v}
def dotbank(p,bank):
 lo=hi=0
 for k,v in p.items():
  a,b=bank[k]
  if v>=0:lo+=v*a;hi+=v*b
  else:lo+=v*b;hi+=v*a
 return lo,hi
def hashpoly(p):return hashlib.sha256(json.dumps(sorted(p.items()),separators=(',',':')).encode()).hexdigest()
def parity(p):return (-1)**sum(p[i]>p[j] for i in range(len(p)) for j in range(i+1,len(p)))
# Integer chart substitution numerator 12. xi rows from source, new coord by permuting particles.
XI=((6,2,1),(-6,2,1),(0,-4,1),(0,0,-3))
def chart(p):
 a,b,c,e=[XI[j] for j in p]
 return tuple(tuple(r) for r in [(a[i]-b[i] for i in range(3)),(a[i]+b[i]-2*c[i] for i in range(3)),(a[i]+b[i]+c[i]-3*e[i] for i in range(3))])
def matmul(a,b):return tuple(tuple(sum(a[i][k]*b[k][j] for k in range(3)) for j in range(3)) for i in range(3))
def group_controls():
 per=list(permutations(range(4)));c={p:chart(p) for p in per};w=(6,2,1)
 for p,T in c.items():
  req(all(sum(w[k]*T[k][i]*T[k][j] for k in range(3))==(144*w[i] if i==j else 0) for i in range(3) for j in range(3)),'metric')
  for q,U in c.items():
   v=tuple(p[q[i]] for i in range(4))
   req(matmul(U,T)==tuple(tuple(12*x for x in r) for r in c[v]),'group composition')
 # Pair orbits under first-three permutations, generic abstract four labels only.
 pairs=[(0,1),(0,2),(1,2),(0,3),(1,3),(2,3)]
 s3=[p for p in per if p[3]==3]
 def tr(e,p):return tuple(sorted((p[e[0]],p[e[1]])))
 rem=set(product(pairs,pairs));sizes=[]
 while rem:
  a,b=min(rem);orb={(tr(a,p),tr(b,p)) for p in s3};rem-=orb;sizes.append(len(orb))
 req(sorted(sizes)==[3,3,3,3,6,6,6,6],'ordered orbit split')
 return {'group24':True,'all576_compositions':True,'metric':True,'raw_ordered_orbit_sizes':sorted(sizes)}
def generic():
 source();guard();req(Path('SUPPLEMENTARY-GENERIC.json').is_file(),'mandatory supplemental controls before timing');plan=plan_keys();gc=group_controls()
 # Unrelated positive anisotropic 3x3 matrices with signed offdiagonal entries (no physical nodes/charts).
 mp={}
 for i in range(64):
  a=(i%7-3,i%5-2,i%11-5);b=(i%3-1,i%13-6,i%4-2)
  M=update(update((11+i,17+i,23+i,0,0,0),a,3+i%4),b,2+i%3)
  req(M not in mp,'generic uniqueness');mp[M]=1+i%5
 guard();t=time.perf_counter();bank=moment_bank(mp,32,plan);mt=time.perf_counter()-t
 # Exact proper cov degree 14 diagonal and offdiag, sign/zero controls.
 keys,deps,out=plan;keyidx={k:i for i,k in enumerate(keys)};M=(5,8,12,1,-1,2);det,W=wick_values(M,deps);_,ad=adj(M)
 req(W[keyidx[(1,0,0,0,1,0)]]==D*ad[1],'proper signed covariance')
 req(W[keyidx[(7,0,0,7,0,0)]]==factorial(7)*(D*ad[0])**7,'degree14 recurrence')
 try:adj((1,1,1,2,0,0))
 except ValueError:pass
 else:raise ValueError('nonPD accepted')
 req(moment_exact_base(plan)[(1,0,0,1,0,0)]==2,'base covariance')
 # Synthetic complex polys degree<=7 with parity L=3; generic deterministic integer coefficients, 85 terms each.
 base=[]
 for n in (3,5,7):
  for a in tuples((n+3)//2):
   for b in tuples((n-3)//2):
    if (a[0]+b[0])%2:base.append(a+b)
 req(len(base)>=85,'synthetic pool')
 polys=[{k:(-1 if (j+i)%3==0 else 1)*(1+(i*17+j*13)%37) for j,k in enumerate(base[i:]+base[:i])} for i in range(4)]
 req(all(len(p)==85 for p in polys),'synthetic term count')
 t=time.perf_counter();rec=[]
 for p in polys:
  for q in polys:
   m=prodpoly(p,q);rec.append((hashpoly(m),dotbank(m,bank)))
 ptme=time.perf_counter()-t
 # Generic Hermitian products and strict directed LDL controls.
 req(all(rec[4*i+j][1]==rec[4*j+i][1] for i in range(4) for j in range(4)),'generic Hermitian')
 try:div(pt(1),pt(-1))
 except AssertionError:pass
 else:raise ValueError('nonpositive denominator')
 req(not ld([[pt(-1)]])['pass_'] and ld([[pt(2),pt(1)],[pt(1),pt(2)]])['pass_'],'LDL positive/negative')
 # We retain all generic rows, timings and exact forecast; no target basis or nodes called here.
 elapsed=time.time()-START;forecast=elapsed+4*(31152/64)*mt+4*(2211/16)*ptme+180
 # Complete raw primitive+bank+matrix receipts upper bound estimate conservative.
 evidence=scratch()+len(json.dumps(list(bank.items())))*3+31152*150+2211*150+66*66*800+16*2**20
 ok=forecast<1150 and evidence<112*2**20
 save('GENERIC-BANK.json',[[k,v] for k,v in bank.items()]);save('GENERIC-PRODUCTS.json',rec)
 save('ACTUAL-ADMISSION.json',{'status':'PASS' if ok else 'CAPACITY NONWIN','moment_seconds':mt,'product_seconds':ptme,'elapsed':elapsed,'forecast_seconds':forecast,'forecast_evidence':evidence,'generic_keys':len(plan[2]),'dependency_keys':len(plan[0]),'rss_KiB':resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,'controls':gc,'scope':'generic only no actual target basis/moments/beta'})
 print(Path('ACTUAL-ADMISSION.json').read_text(),flush=True)
def ld(A):
    n=len(A);L=[[ZERO]*n for _ in range(n)];pivs=[]
    for i in range(n):
        d=sub(A[i][i],ipsum(mul(sq(L[i][k]),pivs[k]) for k in range(i)));pivs.append(d)
        if d[0]<=0:return dict(pass_=False,index=i,pivots=pivs,kind="strict negative" if d[1]<0 else "unresolved")
        for j in range(i+1,n):
            z=sub(A[j][i],ipsum(mul(mul(L[j][k],L[i][k]),pivs[k]) for k in range(i)))
            L[j][i]=div(z,d)
    return dict(pass_=True,pivots=pivs)
# Target-only exact homogeneous projector and creator chart.
def clean(p):return {k:v for k,v in p.items() if v}
@lru_cache(None)
def expand3(a,T):
 p={(0,0,0):1}
 for i,n in enumerate(a):
  row=T[i]
  for _ in range(n):
   q=Counter()
   for u,c in p.items():
    for j,v in enumerate(row):
     if v:
      z=list(u);z[j]+=1;q[tuple(z)]+=c*v
   p=clean(q)
 return p
def transform(k,T):
 a,b=k[:3],k[3:]
 return {x+y:u*v for x,u in expand3(a,T).items() for y,v in expand3(b,T).items()}
def project(k,per):
 p=Counter()
 for g,T,sg in per:
  v=sg*((4 if g[3]==3 else 0)-1)
  for m,c in transform(k,T).items():p[m]+=v*c
 return clean(p)
def occnorm(k):
 return prod(factorial(n)*(2*(1,3,6)[i%3])**n for i,n in enumerate(k))
def idot(p,q):return sum(v*q.get(k,0)*occnorm(k) for k,v in p.items())
def primitive(p):
 p=clean(p)
 if not p:return p
 g=reduce(gcd,map(abs,p.values()))
 z={k:v//g for k,v in p.items()}
 if z[min(z)]<0:z={k:-v for k,v in z.items()}
 return z
def orth(p,bs):
 for q in bs:
  qn=idot(q,q);pq=idot(p,q)
  if pq:p=primitive({k:qn*p.get(k,0)-pq*q.get(k,0) for k in p.keys()|q.keys()})
 return primitive(p)
@lru_cache(None)
def herm(k):
 if sum(k)==0:return {(0,)*6:1}
 i=next(j for j,v in enumerate(k) if v);a=list(k);a[i]-=1
 P=herm(tuple(a));r=Counter();j=(i+3)%6
 for u,v in P.items():
  w=list(u);w[i]+=1;r[tuple(w)]+=v
  if u[j]:
   w=list(u);w[j]-=1;r[tuple(w)]-=2*(1,3,6)[i%3]*u[j]*v
 return clean(r)
def herm_apply(p):
 r=Counter()
 for k,v in p.items():
  for m,c in herm(k).items():r[m]+=v*c
 return clean(r)
def verify_shell(p,n):
 req(all(sum(k[:3])-sum(k[3:])==3 and (k[0]+k[3])%2 and sum(k)<=n for k in p),'L/parity/degree')
 q=Counter()
 for k,v in p.items():
  q[k]+=(sum(k)-n)*v
  for i in range(3):
   if k[i] and k[i+3]:
    t=list(k);t[i]-=1;t[i+3]-=1;q[tuple(t)]-=4*(1,3,6)[i]*k[i]*k[i+3]*v
 req(not clean(q),'exact oscillator shell')
def whole_basis():
 per=[(g,chart(g),parity(g)) for g in permutations(range(4))]
 bs=[];census=[]
 for n in (3,5,7):
  guard();B=[];nc=0;nx=0;nz=0
  for a in tuples((n+3)//2):
   for b in tuples((n-3)//2):
    k=a+b;nc+=1
    # x-even vanishes under up transposition; analytical completeness, all x-odd projected.
    if (a[0]+b[0])%2==0:continue
    nx+=1;P=project(k,per)
    v=orth(P,B)
    if not v:nz+=1;continue
    req(all(idot(v,w)==0 for w in B),'exact homogeneous orthogonality')
    B.append(v)
  for v in B:
   # S3 alternating and S4 antisymmetric component removed exactly on homogeneous coefficients.
   check=Counter()
   for g,T,sg in per:
    vv=Counter()
    for k,c in v.items():
     for m,d in transform(k,T).items():vv[m]+=c*d
    vv=clean(vv)
    if g[3]==3:req(vv=={k:sg*c*12**n for k,c in v.items()},'S3 alternating')
    for k,c in vv.items():check[k]+=sg*c
   req(not clean(check),'S4 removal')
   P=herm_apply(v);verify_shell(P,n);req(len(P)<=85,'symbolic basis cap')
   bs.append((n,v,P,idot(v,v)))
  census.append({'shell':n,'full_free':nc,'x_odd':nx,'rank':len(B),'dependent':nz})
 req(census[0]['rank']==1 and census[1]['rank']==5 and len(bs)<=66,'inherited rank/cap')
 return bs,census
V=((6,0,0),(3,3,0),(-3,3,0),(3,1,2),(-3,1,2),(0,-2,2))
def actual_nodes():
 nodes=[(a,a+1) for a in range(64)]+[(a,a+8) for a in range(64,256,8)]
 req(len(nodes)==88 and sum(b-a for a,b in nodes)==256,'nodes')
 return [(a*a+a*b+b*b,b-a) for a,b in nodes]
def actual_maps(ns):
 one=Counter();two=Counter()
 for i in (0,3):
  for h,w in ns:one[update(M0,V[i],h)]+=3*w
 # Same-family same/distinct four reps; mixed ordered two reps.
 classes=[(0,0,3,True),(0,1,6,True),(3,3,3,True),(3,4,6,True),(0,3,12,False),(0,5,6,False)]
 raw=[]
 for i,j,m,tri in classes:
  count=0
  for a,(h,w) in enumerate(ns):
   for b,(k,z) in enumerate(ns):
    if tri and b<a:continue
    count+=1;two[update(update(M0,V[i],h),V[j],k)]+=m*w*z*(2 if tri and b>a else 1)
  raw.append([i,j,m,tri,count])
 req(sum(one.values())==1536 and sum(two.values())==1536**2 and sum(x[-1] for x in raw)==31152,'full raw orbit weights')
 return one,two,raw
def orbit_proof():
 pairs=[(0,1),(0,2),(1,2),(0,3),(1,3),(2,3)];s3=[p for p in permutations(range(4)) if p[3]==3]
 # Exact vector identities direct inverse chart. Squared differences sum=4R².
 req(all(tuple((XI[i][j]-XI[k][j])//2 for j in range(3))==v and all((XI[i][j]-XI[k][j])%2==0 for j in range(3)) for (i,k),v in zip(pairs,V)),'pair vectors')
 req(all(sum(v[i]*v[j] for v in V)==([72,24,12][i] if i==j else 0) for i in range(3) for j in range(3)),'pair squared sum')
 def tr(i,p):return pairs.index(tuple(sorted(p[x] for x in pairs[i])))
 covered=set();proof=[]
 for i,j,m,sw in [(0,0,3,True),(0,1,6,True),(3,3,3,True),(3,4,6,True),(0,3,12,False),(0,5,6,False)]:
  ob={(tr(i,p),tr(j,p)) for p in s3}
  if not sw:ob|={(b,a) for a,b in ob}
  if sw:req((j,i) in ob,'same-family swap')
  req(len(ob)==m and not covered&ob,'ordered orbit')
  covered|=ob;proof.append([i,j,sorted(ob)])
 req(len(covered)==36,'all pairs')
 return proof
def beta_calc(ns):
 omega=Q(7,25);pi,gamma=constants(omega);mu=b=ZERO
 for h,w in ns:
  a=Q(h,3072)*Q(2,3);x=32*a;z=mul(expneg(x.numerator,x.denominator),pt(Q(6*w,32)))
  mu=add(mu,z);b=add(b,mul(z,pt(a)))
 mu=mul(mu,gamma);b=mul(b,gamma);req(b[1]<pt(3*omega/32)[0],'strict slope')
 beta=add(pt(omega+(1-Q(3,16))*12*omega),add(mu,sc(b,32)))
 return gamma,beta,{'pi':pi,'gamma':gamma,'mu':mu,'slope':b,'beta':beta,'free':pt(13*omega)}
def gate(bs,Ndiag,M,B,gamma,pole,l):
 gap=sub(pole,pt(l))
 if gap[0]<=0:return {'status':'INELIGIBLE','gap':gap}
 n=len(bs);A=[[ZERO]*n for _ in range(n)];dg=(gap[0],gap[0])
 for i in range(n):
  guard()
  for j in range(i+1):
   h=pt((Q(7,25)*(bs[i][0]+4)-l)*Ndiag[i]) if i==j else ZERO
   A[i][j]=A[j][i]=add(h,sub(mul(gamma,M[i][j]),div(B[i][j],dg)))
 z=ld(A);return {'status':'PASS' if z['pass_'] else 'NONWIN','gap':gap,'A':A,'LDL':z}
def target():
 c=json.load(open('INDEPENDENT-PRELOCK-PASS.json'));req(c['status']=='PASS' and c['prelock_sha256']==sha('PRELOCK.sha256'),'authorization')
 a=json.load(open('ACTUAL-ADMISSION.json'));req(a['status']=='PASS' and a['forecast_evidence']<112*2**20 and time.time()-START+4*(31152/64)*a['moment_seconds']+4*(2211/16)*a['product_seconds']+180<1150,'live forecast')
 source();guard();plan=plan_keys();ob=orbit_proof();ns=actual_nodes();one,two,raw=actual_maps(ns)
 save('PRIMITIVES.json',{'orbits':ob,'nodes':ns,'raw':raw,'one':list(one.items()),'two':list(two.items())})
 bs,census=whole_basis();save('BASIS.json',{'census':census,'rows':[[n,sorted(v.items()),sorted(p.items()),N] for n,v,p,N in bs]})
 bank1=moment_bank(one,32,plan);bank2=moment_bank(two,1024,plan)
 save('MOMENTS.json',{'keys':[k for _,_,k in plan[2]],'bank1':list(bank1.values()),'bank2':list(bank2.values())})
 Ndiag=[row[3] for row in bs];base=moment_exact_base(plan);n=len(bs)
 M=[[ZERO]*n for _ in range(n)];M2=[[ZERO]*n for _ in range(n)];hashes=[]
 for i in range(n):
  guard()
  for j in range(i+1):
   p=prodpoly(bs[i][2],bs[j][2]);req(set(p)<=set(base),'complete product keys')
   ex=sum(v*base[k] for k,v in p.items());req(ex==(Ndiag[i] if i==j else 0),'exact complete Gram')
   M[i][j]=M[j][i]=dotbank(p,bank1);M2[i][j]=M2[j][i]=dotbank(p,bank2);hashes.append([i,j,hashpoly(p)])
  guard()
 gamma,beta,brec=beta_calc(ns);save('BETA.json',brec)
 B=[[ZERO]*n for _ in range(n)]
 for i in range(n):
  guard()
  for j in range(i+1):
   z=sub(M2[i][j],ipsum(mul(mul(M[i][k],M[k][j]),pt(Q(1,Ndiag[k]))) for k in range(n)))
   B[i][j]=B[j][i]=mul(sq(gamma),z)
 req(all(B[i][i][1]>=0 for i in range(n)),'PSD identity guard')
 save('MATRIX.json',{'Ndiag':Ndiag,'product_hashes':hashes,'M':M,'M2':M2,'B':B})
 L1=Q('3.715488556990680');L2=Q('3.656822405114725')
 save('RESULT.json',{'primary':gate(bs,Ndiag,M,B,gamma,beta,L1),'secondary':gate(bs,Ndiag,M,B,gamma,beta,L2),'free_primary':gate(bs,Ndiag,M,B,gamma,pt(13*Q(7,25)),L1),'free_secondary':gate(bs,Ndiag,M,B,gamma,pt(13*Q(7,25)),L2),'resources':{'elapsed':time.time()-START,'rss_KiB':resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,'scratch':scratch()}})
if __name__=='__main__':
 req(os.sched_getaffinity(0)=={6} and resource.getrlimit(resource.RLIMIT_AS)[0]<=1073741824,'CPU/AS')
 if sys.argv[1]=='generic':generic()
 elif sys.argv[1]=='target':target()
 else:raise ValueError('mode')
