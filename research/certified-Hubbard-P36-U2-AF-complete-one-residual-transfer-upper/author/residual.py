from pathlib import Path
from fractions import Fraction as F
from decimal import Decimal as D,localcontext
from collections import Counter,defaultdict
import json,sys,time,math
start=time.monotonic()
U_HUBBARD=2
Z=(0,0);ONE=(1,0);powers=[(1,0),(0,1),(-1,1),(-1,0),(0,-1),(1,-1)]
def add(a,b):return(a[0]+b[0],a[1]+b[1])
def sub(a,b):return(a[0]-b[0],a[1]-b[1])
def mul(a,b):return(a[0]*b[0]-a[1]*b[1],a[0]*b[1]+a[1]*b[0]+a[1]*b[1])
def conj(a):return(a[0]+a[1],-a[1])
def sc(a,x):return(a[0]*x,a[1]*x)
def norma(a):return a[0]*a[0]+a[0]*a[1]+a[1]*a[1]
def sumi(it):
 a=Z
 for b in it:a=add(a,b)
 return a
def pyfrac(x):return F(x)
def ir(a):
 x,y=map(F,a);assert x.denominator==y.denominator==1
 return x.numerator,y.numerator
def log(*x):print(*x,'elapsed',time.monotonic()-start,flush=True)
def real(x):
 assert x[1]==0
 return x[0]
def pairdif(a,b):
 return ((a//6-b//6)%6,(a%6-b%6)%6)
def qclass(x,y):
 return min((x%6,y%6),((x+3)%6,(y+3)%6))
def plus(p,q):return qclass(p[0]+q[0],p[1]+q[1])
def phase(k,r):
 return powers[((k//6)*r[0]+(k%6)*r[1])%6]
p=json.loads(Path('parent-candidate.json').read_text())
pairs=[tuple(x) for x in p['pairs']];Dbase=p['q_denominator'];assert Dbase==2**40
qr={int(k):int(v) for k,v in p['q_numerator'].items()}
assert set(qr)==set(range(5)) and qr[0]==Dbase
eps=lambda k:-(2,1,-1,-2,-1,1)[k//6]-(2,1,-1,-2,-1,1)[k%6]
assert len(pairs)==18 and len({x for i,j,e in pairs for x in [i,j]})==36
for k,l,e in pairs:assert e==eps(k)<=0 and eps(l)==-e and ((k//6+3)%6)*6+(k%6+3)%6==l
assert Counter(-e for _,_,e in pairs)=={0:5,1:4,2:4,3:4,4:1}
d=[Dbase*Dbase+qr[-e]**2 for _,_,e in pairs]
P=math.prod(Dbase*Dbase+qr[e]**2 for e in range(5));M=36**2*P**4
states=[(-1,-1)]+[(i,a) for i in range(18) for a in range(18)]
G=[1]+[d[i]*d[a] for i,a in states[1:]]
mom=[(0,0)]+[qclass(*pairdif(pairs[a][0],pairs[i][0])) for i,a in states[1:]]
assert Counter(mom[1:])=={qclass(x,y):18 for x in range(6) for y in range(6)}
translations=[(x,y) for x in range(6) for y in range(6) if (x+y)%2==0];assert len(translations)==18
def structure():
 rows=[]
 for x in range(6):
  for y in range(6):
   s=sumi(powers[(x*a+y*b)%6] for a,b in translations)
   assert s==((18,0) if qclass(x,y)==(0,0) else Z)
   rows.append((x,y,*s))
 Path('characters.tsv').write_text('\n'.join('\t'.join(map(str,r)) for r in rows)+'\n')
 Path('metric.tsv').write_text('\n'.join('\t'.join(map(str,(j,*states[j],*mom[j],G[j]))) for j in range(len(G)))+'\n')
 Path('scale.txt').write_text(str(M)+'\n')
def orbitals(sig):
 return [[(k,Dbase),(l,sig*qr[-e])] for k,l,e in pairs]+[[(k,-sig*qr[-e]),(l,Dbase)] for k,l,e in pairs]
def orbitalK(orb):
 return [[(sum(a*b*eps(k) for k,a in x for l,b in y if k==l),0) for y in orb] for x in orb]
def orbitalN(orb,r):
 f=[sumi(sc(phase(k,r),x) for k,x in a) for a in orb]
 return [[mul(conj(a),b) for b in f] for a in f]
def onebody(O):
 # Sparse columns A[row,col], scaled determinant matrix of centered one-body operator.
 A=[{} for _ in G]
 for x,(i,a) in enumerate(states[1:],1):
  val=O[a+18][i]
  if val!=Z:A[0][x]=val;A[x][0]=conj(val)
  for y,(j,b) in enumerate(states[1:],1):
   if x==y:val=sub(sc(O[a+18][a+18],d[i]),sc(O[i][i],d[a]))
   elif i==j:val=sc(O[a+18][b+18],d[i])
   elif a==b:val=sc(O[j][i],-d[a])
   else:continue
   if val!=Z:A[y][x]=val
 for j,col in enumerate(A):
  for i,val in col.items():assert A[i].get(j,Z)==conj(val)
 return A
def refexpect(O,scale):
 return sum(F(real(O[i][i]),d[i]*scale) for i in range(18))
def put(map_,ij,val):
 if val!=Z: map_[ij]=add(map_.get(ij,Z),val)
def left(A,C):
 out={}
 for (i,j),x in C.items():
  for k,a in A[i].items():put(out,(k,j),mul(a,x))
 return out
def right(B,C):
 out={}
 for (i,j),x in C.items():
  for k,b in B[j].items():put(out,(i,k),mul(x,b))
 return out
def dot(A,B):
 if len(A)>len(B):
  return conj(dot(B,A))
 s=Z
 for k,a in A.items():
  b=B.get(k,Z)
  if b!=Z:s=add(s,mul(conj(a),b))
 return s
def metricC(C,side):
 return {ij:sc(val,G[ij[1] if side=='right' else ij[0]]) for ij,val in C.items()}
def compute():
 structure();orb={s:orbitals(s) for s in (1,-1)}
 Kmat={s:orbitalK(orb[s]) for s in orb}
 K={s:onebody(Kmat[s]) for s in orb}
 k0={s:refexpect(Kmat[s],1) for s in orb}
 reps=[(0,0),(1,0)]
 O={(s,r):orbitalN(orb[s],r) for s in orb for r in reps}
 A={sr:onebody(x) for sr,x in O.items()}
 n0={sr:refexpect(x,36) for sr,x in O.items()}
 for s in orb:
  for x in range(6):
   for y in range(6):
    t=refexpect(orbitalN(orb[s],(x,y)),36)
    assert t==n0[s,reps[(x+y)%2]]
  assert 18*sum(n0[s,r] for r in reps)==18
 mu=sum(k0.values())+U_HUBBARD*18*sum(n0[1,r]*n0[-1,r] for r in reps)
 assert mu==F(json.loads(Path('parent-exact.json').read_text())['raw_total'])
 log('structure and exact parent energy match')
 C={};allowed=[];cross=F(0)
 # H-column entries with exact scaling, p=0 singles.
 for s in orb:
  for j in range(1,len(G)):
   if mom[j]!=(0,0):continue
   h=K[s][0].get(j,Z)
   for r in reps:h=add(h,sc(A[s,r][0].get(j,Z),18*U_HUBBARD*n0[-s,r]/36))
   c=ir(sc(h,F(M,G[j])))
   ij=(j,0) if s==1 else (0,j);allowed.append((ij,c))
   if c!=Z:C[ij]=c
   cross+=F(real(mul(conj(h),c)))
 # complete opposite-spin doubles only allowed by magnetic character.
 for i in range(1,len(G)):
  for j in range(1,len(G)):
   if plus(mom[i],mom[j])!=(0,0):continue
   h=sc(sumi(mul(A[1,r][0].get(i,Z),A[-1,r][0].get(j,Z)) for r in reps),F(18*U_HUBBARD,36**2))
   c=ir(sc(h,F(M,G[i]*G[j])));ij=(i,j);allowed.append((ij,c))
   if c!=Z:C[ij]=c
   cross+=F(real(mul(conj(h),c)))
 assert len(allowed)==5868 and len({ij for ij,c in allowed})==5868 and (0,0) not in C
 V=sum(G[i]*G[j]*norma(a) for (i,j),a in C.items())
 assert V>0 and cross==F(V,M)
 Path('residual.tsv').write_text('\n'.join('\t'.join(map(str,(*ij,*val))) for ij,val in sorted(allowed))+'\n')
 log('complete allowed',len(allowed),'nonzero',len(C),'norm/cross exact')
 # Freeze full sparse centered one-body matrices in canonical order.
 with open('matrices.tsv','w') as f:
  for name,B in [('K_up',K[1]),('K_dn',K[-1])]+[(f'A_{s}_{r[0]}_{r[1]}',A[s,r]) for s in (1,-1) for r in reps]:
   for j,col in enumerate(B):
    for i,x in sorted(col.items()):f.write('\t'.join(map(str,(name,i,j,*x)))+'\n')
 CGright=metricC(C,'right');CGleft=metricC(C,'left')
 k_up=real(dot(left(K[1],C),CGright));k_dn=real(dot(CGleft,right(K[-1],C)))
 W=F(k_up+k_dn);terms={'K_up':str(k_up),'K_dn':str(k_dn)}
 for r in reps:
  Y=left(A[1,r],C);Zr=right(A[-1,r],C)
  aa=real(dot(Y,Zr));ag=real(dot(Y,CGright));ga=real(dot(CGleft,Zr))
  terms[f'AaAb_{r}']=str(aa);terms[f'AaG_{r}']=str(ag);terms[f'GAb_{r}']=str(ga)
  W+=18*U_HUBBARD*(F(aa,36**2)+n0[-1,r]*F(ag,36)+n0[1,r]*F(ga,36))
  log('centered contraction rep',r,'Y/Z',len(Y),len(Zr))
  del Y,Zr
 v=F(V,M*M);w=W/(M*M)
 m=dict(M=str(M),allowed=len(allowed),nonzero=len(C),V=str(V),W=str(W),v=str(v),w=str(w),mu=str(mu),cross_scaled=str(cross),k0={str(s):str(k0[s]) for s in orb},n0={str(sr):str(n) for sr,n in n0.items()},terms=terms)
 Path('moments.json').write_text(json.dumps(m,indent=2)+'\n')
 log('exact moments frozen')
def proposal():
 m=json.loads(Path('moments.json').read_text());v=F(m['v']);w=F(m['w']);assert v>0
 with localcontext() as ctx:
  ctx.prec=80
  a=D(v.numerator)/D(v.denominator);b=D(w.numerator)/D(w.denominator)
  tau=2*a/((b*b+4*a*a*a).sqrt()+b)
  assert tau.is_finite() and tau>=0
  n,d=tau.as_integer_ratio();q,r=divmod(n*2**40,d)
  if 2*r>=d:q+=1
 Path('tau.json').write_text(json.dumps(dict(precision=80,native_tau=str(tau),q_numerator=q,q_denominator=2**40),indent=2)+'\n')
 print('sole tau proposal, no energy evaluated')
def score():
 m=json.loads(Path('moments.json').read_text());c=json.loads(Path('tau.json').read_text())
 t=F(c['q_numerator'],c['q_denominator']);v=F(m['v']);w=F(m['w']);mu=F(m['mu'])
 assert t>=0 and v>0 and c['q_denominator']==2**40
 norm=1+t*t*v
 E=mu+(-2*t*v+t*t*w)/norm
 H=mu*norm-2*t*v+t*t*w;assert H/norm==E
 x=E*10**10;k=-((-x.numerator)//x.denominator);U=F(k,10**10)
 assert E<=U and U-E<F(1,10**10) and E>=F('-41.849568')
 out=dict(raw_total=str(E),outward_total=str(U),outward_display=f'{k/10**10:.10f}',raw_display=float(E),parent_raw=str(mu),improvement=str(mu-E),improvement_display=float(mu-E),v=str(v),v_display=float(v),w=str(w),w_display=float(w),tau=str(t),norm=str(norm),H=str(H),material_gate='-41.1',material_pass=U<=F('-41.1') and E<=F('-41.1'),stretch_gate='-41.3',stretch_pass=U<=F('-41.3') and E<=F('-41.3'),known_lower='-41.849568',width=str(U-F('-41.849568')),previous_verified_upper='-41.0366999783',strict_improvement=U<F('-41.0366999783'),gain_vs_incumbent=str(F('-41.0366999783')-U))
 Path('exact.json').write_text(json.dumps(out,indent=2)+'\n');log('exact final',out['outward_display'],'gain',out['improvement_display'],'material',out['material_pass'],'stretch',out['stretch_pass'])
mode=sys.argv[1]
if mode=='moments':compute()
elif mode=='propose':proposal()
elif mode=='score':score()
else:raise ValueError(mode)
