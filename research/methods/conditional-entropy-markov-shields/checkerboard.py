from fractions import Fraction as F
from itertools import combinations,product
from collections import Counter
from pathlib import Path
import sympy as S,json,hashlib
from calibration import ln,add,mul,endpoint
P=Path(__file__).parent
def I(n):return S.eye(2**n)
def bond(n,i,j):
 A=S.zeros(2**n)
 for k in range(2**n):
  b=(k>>i&1)!=(k>>j&1)
  if b:A[k,k]=-S.Rational(1,4);A[k^(1<<i)^(1<<j),k]=S.Rational(1,2)
  else:A[k,k]=S.Rational(1,4)
 return A
def partial_root(A):
 d=A.rows//2
 return S.Matrix(d,d,lambda i,j:A[2*i,2*j]+A[2*i+1,2*j+1])
def exact_projectors(Ps,H,values,ranks):
 assert sum(Ps,S.zeros(H.rows))==S.eye(H.rows)
 for i,P in enumerate(Ps):
  assert P==P.T and P*P==P and S.trace(P)==ranks[i]
  assert H*P==values[i]*P
  for j,Q in enumerate(Ps):
   if i!=j:assert P*Q==S.zeros(H.rows)
# Triangle A=root0, B1=side neighbor1, B2=diagonal neighbor2.
Hs=bond(3,0,1)+bond(3,1,2);Hd=bond(3,0,2);H3=Hs+Hd
Pu=I(3)/4-Hd;Ph=(H3+3*I(3)/4)*S.Rational(2,3);Pv=I(3)-Pu-Ph
exact_projectors([Pu,Pv,Ph],H3,[-S.Rational(3,4),-S.Rational(3,4),S.Rational(3,4)],[2,2,4])
assert Hs*Pu==S.zeros(8) and Hs*Pv==-Pv and Hs*Ph==Ph/2
assert Hd*Pu==-3*Pu/4 and Hd*Pv==Pv/4 and Hd*Ph==Ph/4
t=F(8,5);den=3+9*t-3*t*t-t**3;assert den>0
u=8*t*t/den;v=t*u;Z=2*u+2*v+4
rho=(u*Pu+v*Pv+Ph)/Z;assert S.trace(rho)==1
Bsing=I(2)/4-bond(2,0,1)
p_s=(u+3*v)/(4*(u+v+2));p_t=(3*u+v+8)/(12*(u+v+2));rb=p_s/p_t
assert p_s>0 and p_t>0 and p_s+3*p_t==1
assert partial_root(rho)==p_s*Bsing+p_t*(I(2)-Bsing)
assert rb==t*t and u*u*rb==v*v
# Formal log identities: coefficient matrices of ln u and ln v exactly.
assert Hd-I(3)/4==-Pu
assert 2*Hs/3-Hd/3-I(3)/4==-Pv
# A3 = ln Z -a/2-d/4+ln p_t+ln rb/4 ; net global beta d=ln u-ln v/3.
a_tri=mul(F(2,3),ln(v));d=add(ln(u),mul(F(-1,3),ln(v)))
A3=add(ln(Z),mul(F(-1,2),a_tri),mul(F(-1,4),d),ln(p_t),mul(F(1,4),ln(rb)))
assert d[0]>0
# exact aggregated coefficient equality follows from rb=(v/u)^2:
# d=a-(1/2)ln rb. No interval overlap proxy for operator identity.
# K4 full crossed complete graph, A=root0, B three past sites.
H4=sum((bond(4,i,j)for i,j in combinations(range(4),2)),S.zeros(16))
vals=[-S.Rational(3,2),-S.Rational(1,2),S.Rational(3,2)]
Ps=[]
for x in vals:
 q=I(4)
 for y in vals:
  if x!=y:q=q*(H4-y*I(4))/(x-y)
 Ps.append(q)
exact_projectors(Ps,H4,vals,[2,9,5])
P0,P1,P2=Ps
r=F(5);Z4=2*r**3+9*r*r+5
rho4=(r**3*P0+r*r*P1+P2)/Z4;assert S.trace(rho4)==1
P_Blow=I(3)/2-2*H3/3
pbl=(r**3+3*r*r)/(2*Z4);pbh=(3*r*r+5)/(4*Z4);rb4=pbl/pbh
assert pbl>0 and pbh>0 and 4*(pbl+pbh)==1
assert partial_root(rho4)==pbl*P_Blow+pbh*(I(3)-P_Blow)
assert H4-3*I(4)/2==-3*P0-2*P1
beta=ln(r);A4=add(ln(F(3*r*r+5,4)),mul(F(-3,2),beta),mul(F(1,2),ln(rb4)))
b4=add(mul(2,beta),mul(F(-2,3),ln(rb4)))
assert b4[0]>0
print('PASS exact rational spectral projectors, reference marginals and formal log operator identities')
# Geometry: actual checkerboard crossed squares and lex past shields, category counts.
geom=[]
for M in (12,14,20):
 V=list(product(range(M),repeat=2));N=M*M
 md=lambda p:(p[0]%M,p[1]%M)
 def edge(a,b):return tuple(sorted((md(a),md(b))))
 G={1:set(),2:set()}
 def typ(e):
  a,b=e;return 1 if a[0]==b[0]or a[1]==b[1]else 2
 for x,y in V:
  if (x+y)%2:
   for a,b in combinations([(x+dx,y+dy)for dx,dy in product((0,1),repeat=2)],2):
    e=edge(a,b);G[typ(e)].add(e)
 assert len(G[1])==2*N and len(G[2])==N
 C={x:Counter()for x in ('tri_side','tri_diag','tri_BB','K4_AB','K4_BB')}
 roots=Counter();bad=0;bad_types=Counter()
 for x,y in V:
  A=(x,y)
  if (x+y)%2==0:
   B=[md((x,y-1)),md((x+1,y-1))];roots['triangle']+=1
   aa=edge(A,B[0]);ab=edge(A,B[1]);bb=edge(*B)
   assert aa in G[1]and ab in G[2]and bb in G[1]
   C['tri_side'].update([aa,bb]);C['tri_diag'].update([ab]);C['tri_BB'].update([bb])
  else:
   B=[md((x-1,y-1)),md((x,y-1)),md((x-1,y))];roots['K4']+=1
   C['K4_AB'].update(edge(A,b)for b in B);C['K4_BB'].update(edge(a,b)for a,b in combinations(B,2))
   assert all(edge(a,b)in G[typ(edge(a,b))]for a,b in combinations([A]+B,2))
  if any((b[1],b[0])>=(A[1],A[0])for b in B):
   bad+=1;bad_types['triangle' if (x+y)%2==0 else 'K4']+=1
 assert roots['triangle']==roots['K4']==N//2 and bad==3*M//2 and bad_types=={'triangle':M//2,'K4':M}
 # average actual all weighted-graph automorphisms in signed D4 and period2 translation group
 CC={x:Counter()for x in C};ng=0
 for swap,sx,sy,ox,oy in product((0,1),(-1,1),(-1,1),range(2),range(2)):
  def f(a):
   x,y=a
   if swap:x,y=y,x
   return md((sx*x+ox,sy*y+oy))
  if any({tuple(sorted(map(f,e)))for e in G[k]}!=G[k]for k in G):continue
  for i,j in product(range(0,M,2),repeat=2):
   def g(a):
    x,y=f(a);return md((x+i,y+j))
   ng+=1
   for k,c in C.items():
    for e,vv in c.items():CC[k][tuple(sorted(map(g,e)))]+=vv
 coeff={}
 for k,c in CC.items():
  coeff[k]=[]
  for t0,E in G.items():
   w={c.get(e,0)for e in E};assert len(w)==1
   coeff[k].append(F(next(iter(w)),ng))
 assert coeff=={'tri_side':[F(1,2),F(0)],'tri_diag':[F(0),F(1,2)],'tri_BB':[F(1,4),F(0)],'K4_AB':[F(1,2),F(1,2)],'K4_BB':[F(1,2),F(1,2)]}
 # tri side averaged (a/2-ln rb/4)=d/2 exactly; diag d/2.
 # K4 side/diag = beta-ln rb4/3 = b4/2.
 geom.append(dict(M=M,N=N,roots=dict(roots),boundary_violating=bad,boundary_types=dict(bad_types),automorphism_count=ng,coeff={k:list(map(str,w))for k,w in coeff.items()}))
 print('PASS actual graph/lex shield/edge orbits',M,'bulk roots',N-bad,'boundary fallback',bad)
(P/'geometry.json').write_text(json.dumps(geom,indent=2)+'\n')
# Entropy endpoints actual checkerboard spin-half.
L=F(-1,2);U=F(-506390785,10**9)
C3=add(A3,mul(L,d));T3,m3=endpoint(L,U,C3,d)
A=mul(F(1,2),add(A3,A4));b=mul(F(1,2),add(d,b4));cap=add(A,mul(L,b));T,margin=endpoint(L,U,cap,b)
# same-size uniform triangle optimum, r=5 and exact target unscaled triangle e=L=-.5,
# low projector p=5/6.
tri_un=mul(F(1,3),add(ln(24),mul(F(-5,6),ln(5))))
Ttri,_=endpoint(L,U,tri_un,mul(F(2,9),ln(5)))
# same-reference unconditioned K4 at r=5 (not optimized). w=2 cover, target H4=nL/2.
K4_un=mul(F(1,4),add(ln(Z4),mul(F(-3,2)+2*L,beta)))
Tk4,_=endpoint(L,U,K4_un,mul(F(1,2),beta))
prior4=F('0.011888772');prior10=F('0.013103740');assert T3<prior10 and T3>Ttri and T>prior10 and T>prior4
# finite-T energy upper from affine bound at previous strict threshold: E<= (U+Ta)/(1−T b).
# use A upper, b interval; because numerator negative, dividing by larger denominator gives larger upper.
def eu(T):
 num=U+T*A[1];assert num<0
 den=1-T*b[0];assert den>0
 return num/den
old_E=eu(prior10);assert old_E<L
half=eu(T/2);assert half<L
# boundary error uniform norm of K3/K4, use coarse 20 times missing roots.
# |K|<= |A|+3/4 sum abs couplings; each endpoint chosen finite exact logs.
absmax=lambda q:max(abs(q[0]),abs(q[1]))
K3n=absmax(A3)+F(3,4)*(absmax(a_tri)+absmax(d)+absmax(add(a_tri,mul(-1,ln(rb)))))
K4n=absmax(A4)+F(9,4)*(absmax(beta)+absmax(add(beta,mul(F(-2,3),ln(rb4)))))
assert max(K3n,K4n)+ln(2)[1]<20
# Exact finite seam correction: y=0 has M/2 of each root type; x=0
# additionally M/2 full square roots (odd y). Sum fallback ln2−K bounded
# by individual conservative norm. Result S/N<=A+b e+C_boundary/M.
C_boundary=(ln(2)[1]+K3n)/2+ln(2)[1]+K4n
finite_M=4*(int(T*C_boundary/margin)//4+1);assert L-T*(cap[1]+C_boundary/finite_M)>U
finite_examples={}
for TT in (F('.012'),F('.013'),F('.014'),F('.015')):
 mm=L-U-TT*cap[1];assert mm>0
 m=4*(int(TT*C_boundary/mm)//4+1);assert L-TT*(cap[1]+C_boundary/m)>U
 finite_examples[str(TT)]=m
out=dict(L=str(L),U=str(U),triangle_reference_t=str(t),u=str(u),v=str(v),rB=str(rb),triangle_A_upper=str(A3[1]),triangle_b_upper=str(d[1]),triangle_entropy_upper=str(C3[1]),triangle_T=str(T3),triangle_margin=str(m3),K4_r=str(r),K4_rb=str(rb4),K4_A_upper=str(A4[1]),K4_b_upper=str(b4[1]),mixed_A_lower=str(A[0]),mixed_A_upper=str(A[1]),mixed_b_lower=str(b[0]),mixed_b_upper=str(b[1]),mixed_entropy_upper=str(cap[1]),mixed_strict_T=str(T),strict_margin=str(margin),triangle_unconditioned_T=str(Ttri),K4_unconditioned_same_reference_T=str(Tk4),prior_best_unconditioned4=str(prior4),prior_best_unconditioned10=str(prior10),interplaquette_exchange_upper_at_old_T=str(old_E+F(1,2)),interplaquette_exchange_upper_at_half_T=str(half+F(1,2)),finite_boundary_C=str(C_boundary),finite_M_sufficient_at_strict_T=finite_M,finite_M_sufficient_examples=finite_examples)
(P/'checkerboard_certified.json').write_text(json.dumps(out,indent=2)+'\n')
print('PASS exact thermal endpoints',json.dumps(out))
