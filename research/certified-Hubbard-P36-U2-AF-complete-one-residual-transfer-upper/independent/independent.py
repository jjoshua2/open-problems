import json, itertools as it, math,time
from fractions import Fraction as F
from decimal import Decimal,localcontext
from pathlib import Path
from collections import Counter
A=Path('../p36_u2_af_residual')
Z=(0,0); ONE=(1,0)
def add(x,y):return x[0]+y[0],x[1]+y[1]
def neg(x):return -x[0],-x[1]
def mul(x,y):
 a,b=x;c,d=y
 ac=a*c;bd=b*d
 return ac-bd,(a+b)*(c+d)-ac
def sc(x,m):return x[0]*m,x[1]*m
def cj(x):return x[0]+x[1],-x[1]
def summ(xs):
 a=b=0
 for x,y in xs:a+=x;b+=y
 return a,b
def real(x):assert x[1]==0;return x[0]
def ints(x):
 a,b=map(F,x);assert a.denominator==b.denominator==1
 return int(a),int(b)
def norm(x):return real(mul(cj(x),x))
P=[ONE]
for i in range(5):P.append(mul(P[-1],(0,1)))
assert mul(P[-1],(0,1))==ONE and P[3]==(-1,0)
sites=list(it.product(range(6),repeat=2))
eps=lambda k:-real(add(add(P[k//6],cj(P[k//6])),add(P[k%6],cj(P[k%6]))))
phase=lambda k,r:P[((k//6)*r[0]+(k%6)*r[1])%6]
pair=lambda k:(k//6,k%6)
def shift(k):return ((k//6+3)%6)*6+(k%6+3)%6
def klass(p):return min(tuple(x%6 for x in p),tuple((x+3)%6 for x in p))
def sm(p,q):return klass(tuple(a+b for a,b in zip(p,q)))
p=json.loads((A/'parent-candidate.json').read_text());D=p['q_denominator'];qs={int(k):v for k,v in p['q_numerator'].items()}
pairs=[tuple(x) for x in p['pairs']]
assert D==2**40 and qs[0]==D and set(qs)==set(range(5))
assert len(pairs)==18 and len(set(k for a,b,e in pairs for k in (a,b)))==36
for a,b,e in pairs:assert b==shift(a) and eps(a)==e<=0 and eps(b)==-e and (e<0 or a<b)
assert Counter(-e for a,b,e in pairs)=={0:5,1:4,2:4,3:4,4:1}
d=[D*D+qs[-e]**2 for a,b,e in pairs]
M=1296*math.prod((D*D+q*q)**4 for q in qs.values())
assert int((A/'scale.txt').read_text())==M
dall=d+d; ref=(1<<18)-1; refprod=math.prod(d)
state=[(-1,-1)]+list(it.product(range(18),repeat=2))
masks=[ref]+[(ref^(1<<i))|(1<<(18+j)) for i,j in state[1:]]
sgn=[1]+[(-1)**(17-i) for i,j in state[1:]]
pref=[1]+[d[i] for i,j in state[1:]]
bits=lambda b:[i for i in range(36) if b>>i&1]
occ=[bits(b) for b in masks]
G=[F(pref[i]**2*math.prod(dall[j] for j in o),refprod) for i,o in enumerate(occ)]
G=[int(g) if g.denominator==1 else (_ for _ in ()).throw(ValueError()) for g in G]
assert G==[1]+[d[i]*d[j] for i,j in state[1:]]
mom=[(0,0)]+[klass(tuple(a-b for a,b in zip(pair(pairs[j][0]),pair(pairs[i][0])))) for i,j in state[1:]]
assert Counter(mom[1:])=={klass(r):18 for r in sites}
metric=''.join('\t'.join(map(str,(i,*state[i],*mom[i],G[i])))+'\n' for i in range(325))
assert metric==(A/'metric.tsv').read_text();Path('metric.tsv').write_text(metric)
translations=[r for r in sites if sum(r)%2==0]
assert len(translations)==18
char=''.join('\t'.join(map(str,(*r,*summ(P[(r[0]*t[0]+r[1]*t[1])%6] for t in translations))))+'\n' for r in sites)
assert char==(A/'characters.tsv').read_text();Path('characters.tsv').write_text(char)
assert all(summ(P[(r[0]*t[0]+r[1]*t[1])%6] for t in translations)==((18,0) if klass(r)==(0,0) else Z) for r in sites)
# Independent explicit column replacement, Slater metric and CAR from ordered occupation masks.
lookup={m:i for i,m in enumerate(masks)};connection=[]
for c,mask in enumerate(masks):
 L=[]
 for p0 in occ[c]:
  deleted=mask^(1<<p0)
  sign0=(-1)**((mask&((1<<p0)-1)).bit_count())
  spectator=math.prod(dall[p] for p in bits(deleted))
  for q0 in range(36):
   if mask>>q0&1:continue
   r=lookup.get(deleted|(1<<q0))
   if r is None:continue
   sign1=(-1)**((deleted&((1<<q0)-1)).bit_count())
   fac=F(pref[c]*pref[r]*sgn[c]*sgn[r]*sign0*sign1*spectator,refprod)
   assert fac.denominator==1
   L.append((r,q0,p0,int(fac)))
 connection.append(L)
print('signed replacement graph',sum(map(len,connection)),'rows',len(connection),flush=True)
def orbit(sig):
 out=[]
 for a,b,e in pairs:out.append({a:D,b:sig*qs[-e]})
 for a,b,e in pairs:out.append({a:-sig*qs[-e],b:D})
 for i,x in enumerate(out):
  for j,y in enumerate(out):
   assert sum(v*y.get(k,0) for k,v in x.items())==(dall[i] if i==j else 0)
 return out
ORB={s:orbit(s) for s in (1,-1)}
def orbK(o):return [[(sum(v*y.get(k,0)*eps(k) for k,v in x.items()),0) for y in o] for x in o]
def orbSite(o,r):
 fs=[summ(sc(phase(k,r),v) for k,v in x.items()) for x in o]
 return [[mul(cj(x),y) for y in fs] for x in fs]
def refexp(O,scale=1):return sum(F(real(O[i][i]),dall[i]*scale) for i in range(18))
def matrix(O):
 # rows keyed by column. Actual determinant phases from masks, not CIS formula.
 cols=[{} for _ in range(325)]
 for c,L in enumerate(connection):
  # diagonal expectation directly occupation difference + exact relative norm.
  new=set(occ[c]); old=set(range(18))
  delta=sum(F(real(O[p][p]),dall[p]) for p in new-old)-sum(F(real(O[p][p]),dall[p]) for p in old-new)
  val=G[c]*delta;assert val.denominator==1
  if val:cols[c][c]=(int(val),0)
  for r,q,p,m in L:
   z=sc(O[q][p],m)
   if z!=Z:cols[c][r]=z
 assert all(cols[r].get(c,Z)==cj(v) for c,l in enumerate(cols) for r,v in l.items())
 return cols
K0={s:orbK(o) for s,o in ORB.items()};K={s:matrix(x) for s,x in K0.items()}
O={(s,r):orbSite(o,r) for s,o in ORB.items() for r in sites}
n0={sr:refexp(x,36) for sr,x in O.items()}
assert all(sum(n0[s,r] for r in sites)==18 for s in ORB)
for s in ORB:
 for r in sites:
  rep=(sum(r)%2,0); t=(r[0]-rep[0],r[1]-rep[1])
  assert n0[s,r]==n0[s,rep]
  # Verify every orbital pair's actual phase relative to representative.
  for i in range(36):
   for j in range(36):
    di=pair(pairs[i%18][0]);dj=pair(pairs[j%18][0]); ph=P[((dj[0]-di[0])*t[0]+(dj[1]-di[1])*t[1])%6]
    assert O[s,r][i][j]==mul(O[s,rep][i][j],ph)
k0={s:refexp(x) for s,x in K0.items()}
mu=sum(k0.values())+2*sum(n0[1,r]*n0[-1,r] for r in sites)
assert mu==F(json.loads((A/'parent-exact.json').read_text())['raw_total'])
print('all 36 literal site phases, exact parent energy',float(mu),flush=True)
# Independent literal all36 residual column. All determinant pairs, including forbidden.
# Only need rank-reference column; use generated actual transition factor.
sitecol={}
for s in ORB:
 for r in sites:
  z=[Z]*325
  for i,q,p,f in connection[0]:z[i]=sc(O[s,r][q][p],f)
  sitecol[s,r]=z
C={};allallowed={};cross=F(0)
for s in ORB:
 for i in range(1,325):
  h=add(K[s][0].get(i,Z),summ(sc(sitecol[s,r][i],F(2,36)*n0[-s,r]) for r in sites))
  if mom[i]!=(0,0):assert h==Z;continue
  z=ints(sc(h,F(M,G[i]))); ij=(i,0) if s==1 else (0,i);allallowed[ij]=z
  if z!=Z:C[ij]=z
  cross+=real(mul(cj(h),z))
for i in range(1,325):
 for j in range(1,325):
  s=summ(mul(sitecol[1,r][i],sitecol[-1,r][j]) for r in sites)
  if sm(mom[i],mom[j])!=(0,0):assert s==Z;continue
  h=sc(s,F(2,1296));z=ints(sc(h,F(M,G[i]*G[j])));allallowed[i,j]=z
  if z!=Z:C[i,j]=z
  cross+=real(mul(cj(h),z))
assert len(allallowed)==5868 and len(C)==4385 and (0,0) not in C
res=''.join('\t'.join(map(str,(*ij,*z)))+'\n' for ij,z in sorted(allallowed.items()))
assert res==(A/'residual.tsv').read_text();Path('residual.tsv').write_text(res)
V=sum(G[i]*G[j]*norm(x) for (i,j),x in C.items())
assert cross==F(V,M)
print('complete all 105625 coefficient slots, allowed',len(allallowed),'nonzero',len(C),'cross match',flush=True)
# Alternate contraction: left multiply and then apply B in reverse sparse trace,
# never author's dot(A*C,C*B^T).  For each C target (i,j), use conjugate(B[k,j])
# to evaluate sum_{k} (A*C)[i,k]*B[j,k].
def left(A):
 Y={}
 for (i,j),x in C.items():
  for k,a in A[i].items():Y[k,j]=add(Y.get((k,j),Z),mul(a,x))
 return Y
def sparse_trace(Y,B):
 acc=Z
 for (i,j),c in C.items():
  t=summ(mul(Y.get((i,k),Z),cj(v)) for k,v in B[j].items() if (i,k) in Y)
  acc=add(acc,mul(cj(c),t))
 return real(acc)
def metric_trace(Y):
 return real(summ(sc(mul(cj(c),Y.get((i,j),Z)),G[j]) for (i,j),c in C.items()))
GC={(i,j):sc(c,G[i]) for (i,j),c in C.items()}
terms={'K_up':metric_trace(left(K[1])),'K_dn':sparse_trace(GC,K[-1])}
W=F(terms['K_up']+terms['K_dn'])
mats=[]
for name,L in [('K_up',K[1]),('K_dn',K[-1])]:mats.extend((name,r,c,*v) for c,col in enumerate(L) for r,v in sorted(col.items()))
# All 36 complete physical onsite expectations computed independently, rather than relying on multiplicity.
for r in sites:
 up=matrix(O[1,r]);dn=matrix(O[-1,r]);Y=left(up);aa=sparse_trace(Y,dn);ag=metric_trace(Y);ga=sparse_trace(GC,dn)
 rep=(sum(r)%2,0)
 if r in [(0,0),(1,0)]:
  terms[f'AaAb_{r}']=aa;terms[f'AaG_{r}']=ag;terms[f'GAb_{r}']=ga
 else:
  # reps evaluated near beginning (0,0 then 1,0 after first row); verify after collecting.
  pass
 W+=2*(F(aa,1296)+n0[-1,r]*F(ag,36)+n0[1,r]*F(ga,36))
 with open('literal-site-terms.tsv','a') as f:print(*r,aa,ag,ga,sep='\t',file=f)
 print('site',r,'exact trace complete',flush=True)
# canonical matrices independently generated reps in author's order only for serialization
for s in (1,-1):
 for r in [(0,0),(1,0)]:
  L=matrix(O[s,r]);name=f'A_{s}_{r[0]}_{r[1]}'
  mats.extend((name,a,c,*v) for c,col in enumerate(L) for a,v in sorted(col.items()))
st=''.join('\t'.join(map(str,row))+'\n' for row in mats)
assert st==(A/'matrices.tsv').read_text();Path('matrices.tsv').write_text(st)
for line in Path('literal-site-terms.tsv').read_text().splitlines():
 x,y,aa,ag,ga=map(int,line.split());r=((x+y)%2,0)
 assert [aa,ag,ga]==[terms[f'AaAb_{r}'],terms[f'AaG_{r}'],terms[f'GAb_{r}']]
v=F(V,M*M);w=W/(M*M)
m=json.loads((A/'moments.json').read_text())
for key,val in dict(M=M,V=V,W=W,v=v,w=w,mu=mu,cross_scaled=cross).items():assert F(m[key])==val
for key,val in terms.items():assert int(m['terms'][key])==val
for s in ORB:
 assert F(m['k0'][str(s)])==k0[s]
 for r in [(0,0),(1,0)]:assert F(m['n0'][str((s,r))])==n0[s,r]
# Exact stationary positive root is inside unique nearest-grid bin, no rerun proposal.
tau=json.loads((A/'tau.json').read_text());Q=tau['q_denominator'];n=tau['q_numerator'];native=F(tau['native_tau'])
assert Q==2**40 and tau['precision']==80 and native>0
assert n-F(1,2)<=native*Q<n+F(1,2)
f=lambda t:v*v*t*t+w*t-v
assert f(F(2*n-1,2*Q))<0<f(F(2*n+1,2*Q))
t=F(n,Q);N=1+t*t*v;HH=mu*N-2*t*v+t*t*w;E=HH/N;U=-((-E*10**10)//1)*F(1,10**10)
assert E<=U and U-E<F(1,10**10) and E>=F('-41.849568')
e=json.loads((A/'exact.json').read_text())
for key,val in dict(raw_total=E,outward_total=U,parent_raw=mu,improvement=mu-E,v=v,w=w,tau=t,norm=N,H=HH,width=U-F('-41.849568')).items():assert F(e[key])==val
assert e['material_pass']==(U<=F('-41.1')) and e['stretch_pass']==(U<=F('-41.3')) and F(e['gain_vs_incumbent'])==F('-41.0366999783')-U
Path('exact.json').write_text(json.dumps(dict(M=str(M),V=str(V),W=str(W),v=str(v),w=str(w),mu=str(mu),tau=str(t),N=str(N),H=str(HH),E=str(E),upper=str(U),improvement=float(mu-E),width=str(U-F('-41.849568')),material=U<=F('-41.1'),stretch=U<=F('-41.3'),gain_vs_incumbent=str(F('-41.0366999783')-U),terms={k:str(z) for k,z in terms.items()}),indent=2)+'\n')
print('PASS exact all36 physical residual expectation, v',float(v),'w',float(w),'upper',float(U),flush=True)
