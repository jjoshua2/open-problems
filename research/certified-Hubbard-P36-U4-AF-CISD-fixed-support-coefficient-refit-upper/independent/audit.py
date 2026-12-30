import json, itertools as it, math,time
from fractions import Fraction as F
from decimal import Decimal,localcontext
from pathlib import Path
from collections import Counter
A=Path('../p36_u4_af_residual')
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
mu=sum(k0.values())+4*sum(n0[1,r]*n0[-1,r] for r in sites)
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
  h=add(K[s][0].get(i,Z),summ(sc(sitecol[s,r][i],F(4,36)*n0[-s,r]) for r in sites))
  if mom[i]!=(0,0):assert h==Z;continue
  z=ints(sc(h,F(M,G[i]))); ij=(i,0) if s==1 else (0,i);allallowed[ij]=z
  if z!=Z:C[ij]=z
  cross+=real(mul(cj(h),z))
for i in range(1,325):
 for j in range(1,325):
  s=summ(mul(sitecol[1,r][i],sitecol[-1,r][j]) for r in sites)
  if sm(mom[i],mom[j])!=(0,0):assert s==Z;continue
  h=sc(s,F(4,1296));z=ints(sc(h,F(M,G[i]*G[j])));allallowed[i,j]=z
  if z!=Z:C[i,j]=z
  cross+=real(mul(cj(h),z))
assert len(allallowed)==5868 and len(C)==4385 and (0,0) not in C
res=''.join('\t'.join(map(str,(*ij,*z)))+'\n' for ij,z in sorted(allallowed.items()))
assert res==(A/'residual.tsv').read_text();Path('residual.tsv').write_text(res)
V=sum(G[i]*G[j]*norm(x) for (i,j),x in C.items())
assert cross==F(V,M)
print('complete all 105625 coefficient slots, allowed',len(allallowed),'nonzero',len(C),'cross match',flush=True)
target=Path('../p36_u4_af_cisd'); donor=Path('../p36_u4_af_group')
allrows=sorted((i,j) for i in range(325) for j in range(325) if sm(mom[i],mom[j])==(0,0))
assert len(allrows)==5869 and set(allrows)==set(allallowed)|{(0,0)}
assert all(z[1]==0 for z in allallowed.values()) and len(allallowed)-len(C)==1483
# Recover exact warm integer state from independently verified grouping labels/values.
gc=json.loads((donor/'scalar.json').read_text());assert gc['active']==list(range(8))
z={}; gl={}
for l in (donor/'groups.tsv').read_text().splitlines():
 g,i,j,a,b=map(int,l.split());assert b==0 and (i,j) not in z
 assert (a,b)==((M,0) if (i,j)==(0,0) else allallowed[i,j])
 z[i,j]=gc['q'][g]*(2**gc['scale_exponents'][g])*a;gl[i,j]=g
assert set(z)==set(allrows)
g=[G[i]*G[j] for i,j in allrows];gmax=max(g)
exps=[]
for m in g:
 e=max(0,(gmax.bit_length()-m.bit_length())//2)
 while (m<<2*e)<gmax:e+=1
 assert gmax<=m*4**e<4*gmax and (e==0 or m*4**(e-1)<gmax)
 exps.append(e)
assert min(exps)==0 and max(exps)==162
rowtext=''.join('\t'.join(map(str,(k,i,j,g[k],exps[k],z[i,j])))+'\n' for k,(i,j) in enumerate(allrows))
assert rowtext==(target/'support.tsv').read_text();Path('support.tsv').write_text(rowtext)
# Candidate native frozen; exact dyadic normalized warm transform and q rounding.
import numpy as np
n=np.asarray([float(F(m*4**e,gmax)) for m,e in zip(g,exps)])
ws=[F(z[ij],2**e) for ij,e in zip(allrows,exps)];mx=max(map(abs,ws));assert mx>0
v0=np.asarray([float(w/mx) for w in ws])*np.sqrt(n)
v0/=np.linalg.norm(v0)
ref0=np.load(target/'warm-v0.npy',allow_pickle=False)
assert ref0.shape==(5869,) and np.all(np.isfinite(ref0)) and np.max(np.abs(ref0-v0))<=2e-16
assert abs(np.linalg.norm(ref0)-1)<=2e-15
native=np.load(target/'native.npz',allow_pickle=False);a=np.asarray(native['a']);v=np.asarray(native['v'])
assert a.shape==v.shape==(5869,) and np.all(np.isfinite(a)) and np.all(np.isfinite(v))
assert np.array_equal(a,v/np.sqrt(n))
imax=int(np.argmax(abs(a)));assert imax==int(native['max_index']) and a[imax]>0
q=list(map(int,(target/'q.txt').read_text().splitlines()))
assert len(q)==5869 and max(map(abs,q))==2**40
mx=F(float(a[imax]));ties=0
for x,y in zip(a,q):
 f=F(float(x))*2**40/mx;k,r=divmod(abs(f.numerator),f.denominator);ties+=2*r==f.denominator
 assert y==(k+(2*r>=f.denominator))*(-1 if f<0 else 1)
new={ij:qi*2**e for ij,qi,e in zip(allrows,q,exps)}
print('complete support',len(allrows),'canceled',1483,'dyadic exps',min(exps),max(exps),'warm v0 maximum difference',np.max(abs(ref0-v0)),'all q exact, ties',ties,flush=True)
# Exact full physical sparse Rayleigh, independent reverse contraction for both fixed states.
states=[{ij:(x,0) for ij,x in w.items() if x} for w in (z,new)]
Ns=[sum(G[i]*G[j]*norm(c) for (i,j),c in L.items()) for L in states]
assert all(N>0 for N in Ns)
def left(A,C):
 Y={}
 for (i,j),x in C.items():
  for k,a in A[i].items():Y[k,j]=add(Y.get((k,j),Z),mul(a,x))
 return Y
def trace(Y,B,C):
 acc=Z
 for (i,j),c in C.items():
  if B is None:t=sc(Y.get((i,j),Z),G[j])
  else:t=summ(mul(Y.get((i,k),Z),cj(z)) for k,z in B[j].items() if (i,k) in Y)
  acc=add(acc,mul(cj(c),t))
 return real(acc)
GC=[{ij:sc(c,G[ij[0]]) for ij,c in L.items()} for L in states]
terms=[];Ws=[]
for C1,GG in zip(states,GC):
 ku=trace(left(K[1],C1),None,C1);kd=trace(GG,K[-1],C1)
 terms.append({'K_up':str(ku),'K_dn':str(kd)});Ws.append(F(ku+kd))
# Exact reality check for every nonzero one-spin matrix element at every literal site.
# Centered A_{r,c} has phase exp(i(k_c-k_r)·x) times real ring rational,
# modulo Q shift giving real +/- sign. For any allowed bra/ket product,
# sum of these magnetic differences=0 modulo Q, making product phase real.
assert all(mom[r]==mom[c] and z[1]==0 for mat in K.values() for c,col in enumerate(mat) for r,z in col.items())
site_terms=[{},{}]
phasechecks=0
for r in sites:
 up=matrix(O[1,r]);dn=matrix(O[-1,r])
 for B in (up,dn):
  for c,col in enumerate(B):
   for rr,x in col.items():
    a,b=mom[c];d,e=mom[rr]
    ph=P[((a-d)*r[0]+(b-e)*r[1])%6]
    assert mul(x,cj(ph))[1]==0;phasechecks+=1
 for s,(C1,GG) in enumerate(zip(states,GC)):
  Y=left(up,C1);aa=trace(Y,dn,C1);ag=trace(Y,None,C1);ga=trace(GG,dn,C1)
  site_terms[s][r]=[aa,ag,ga]
  if r in [(0,0),(1,0)]:
   terms[s][f'AaAb_{r}']=str(aa);terms[s][f'AaG_{r}']=str(ag);terms[s][f'GAb_{r}']=str(ga)
  Ws[s]+=4*(F(aa,1296)+n0[-1,r]*F(ag,36)+n0[1,r]*F(ga,36))
 print('both full-state literal trace site',r,flush=True)
for S in site_terms:
 for r,v in S.items():assert v==S[(sum(r)%2,0)]
Path('literal-site-terms.json').write_text(json.dumps([{str(r):list(map(str,v)) for r,v in S.items()} for S in site_terms],indent=2)+'\n')
print('exact magnetic phase reality proof',phasechecks,'nonzero literal one-spin edges; every supported product phase sums to 0 modulo Q',flush=True)
warm=json.loads((target/'warm-control.json').read_text());parent=json.loads((donor/'exact.json').read_text())
assert Ns[0]==int(warm['N'])==int(parent['N']) and Ws[0]==F(warm['W'])==F(parent['centered_H'])
prev=mu+Ws[0]/Ns[0]
assert prev==F(warm['raw_total'])==F(parent['raw_total']) and terms[0]==warm['terms']
assert int(warm['gmax'])==gmax and warm['scale_min']==min(exps) and warm['scale_max']==max(exps) and warm['count']==len(allrows)
E=mu+Ws[1]/Ns[1];U=-((-E*10**10)//1)*F(1,10**10)
assert E<=U and U-E<F(1,10**10) and E<prev and E<=F('-29.95') and E>F('-30.1') and E>=F('-31.791384')
exact=json.loads((target/'exact.json').read_text());assert terms[1]==exact['terms'] and exact['nonzero']==len(states[1])
for k,x in dict(raw_total=E,outward_total=U,N=Ns[1],W=Ws[1],parent_raw=prev,improvement=prev-E,width=U-F('-31.791384')).items():assert F(exact[k])==x
Path('exact.json').write_text(json.dumps(dict(N=str(Ns[1]),W=str(Ws[1]),raw=str(E),upper=str(U),improvement=str(prev-E),improvement_display=float(prev-E),width=str(U-F('-31.791384')),material=True,stretch=False,warm_N=str(Ns[0]),warm_W=str(Ws[0]),warm_raw=str(prev),warm_v0_max_abs_diff=float(np.max(abs(ref0-v0))),native_ties=ties,phasechecks=phasechecks,nonzero=len(states[1]),terms=terms),indent=2)+'\n')
print('PASS exact warm + final full all36 physical Rayleigh',float(U),'gain',float(prev-E),flush=True)
