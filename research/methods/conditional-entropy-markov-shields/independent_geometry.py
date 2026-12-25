# Independent checkerboard conditional-shield spectral/marginal and orbit audit.
from fractions import Fraction as F
from itertools import combinations,product
from collections import Counter,deque
import sympy as S
def bond(n,i,j):
 # Exact exchange via transposition of spin tensor factors.
 d=2**n;W=S.zeros(d)
 for k in range(d):
  b=((k>>i)^(k>>j))&1;t=k^(b*((1<<i)|(1<<j)));W[t,k]=1
 return W/2-S.eye(d)/4
def ptrace_root(M,n):
 d=1<<(n-1)
 return S.Matrix(d,d,lambda i,j:sum(M[(i<<1)|k,(j<<1)|k]for k in range(2)))
Hside=bond(3,0,1)+bond(3,1,2);Hdiag=bond(3,0,2);H=Hside+Hdiag;I=S.eye(8)
# Exact C2 endpoint singlet and total-spin 3/2 projectors.
P=I/4-Hdiag;Q=(H+3*I/4)*F(2,3);R=I-P-Q
for pr,rank,en,es,ed in [(P,2,-F(3,4),0,-F(3,4)),(R,2,-F(3,4),-1,F(1,4)),(Q,4,F(3,4),F(1,2),F(1,4))]:
 assert pr==pr.T and pr*pr==pr and S.trace(pr)==rank and H*pr==en*pr and Hside*pr==es*pr and Hdiag*pr==ed*pr
assert P*Q==P*R==Q*R==S.zeros(8)
t=F(8,5);u=8*t*t/(3+9*t-3*t*t-t**3);v=t*u;Z=2*u+2*v+4
rho=(u*P+v*R+Q)/Z;assert S.trace(rho)==1
B= S.eye(4)/4-bond(2,0,1);MB=ptrace_root(rho,3)
p_s=F(S.trace(MB*B));p_t=F(S.trace(MB*(S.eye(4)-B)))/3
assert p_s>0 and p_t>0 and MB==p_s*B+p_t*(S.eye(4)-B) and p_s/p_t==t*t
assert Hdiag-I/4==-P and 2*Hside/3-Hdiag/3-I/4==-R
print('Exact triangle projector/marginal and formal log coefficients',u,v,Z,p_s,p_t)
H4=sum((bond(4,i,j)for i,j in combinations(range(4),2)),S.zeros(16));I4=S.eye(16)
# Casimir T²=2H+3, integer eigenvalues 0,2,6; derive polynomial projectors directly.
C=2*H4+3*I4
P0=(C-2*I4)*(C-6*I4)/12;P1=-C*(C-6*I4)/8;P2=C*(C-2*I4)/24
assert P0+P1+P2==I4
for p,e,n in ((P0,0,2),(P1,2,9),(P2,6,5)):
 assert p==p.T and p*p==p and C*p==e*p and S.trace(p)==n
assert P0*P1==P0*P2==P1*P2==S.zeros(16)
r=F(5);Z4=2*r**3+9*r*r+5;rho4=(r**3*P0+r*r*P1+P2)/Z4;M4=ptrace_root(rho4,4);PB=I/2-2*H/3
p_l=F(S.trace(M4*PB))/4;p_h=F(S.trace(M4*(I-PB)))/4
assert M4==p_l*PB+p_h*(I-PB) and p_l>0 and p_h>0 and p_l/p_h==r
assert H4-F(3,2)*I4==-3*P0-2*P1
print('Exact K4 Casimir projector/marginal and formal log coefficients',Z4,p_l,p_h)
# Unconditioned uncrossed plaquette floor using exact ring eigenvalues.
Hring=sum((bond(4,i,(i+1)%4) for i in range(4)),S.zeros(16))
assert min(Hring.eigenvals())==-2
print('Uncrossed four-spin ring lower -2')
# Independent torus orbit by finite generators, not source enumeration of all automorphisms.
for M in (8,10,18):
 V=list(product(range(M),repeat=2));N=M*M
 def mod(a):return (a[0]%M,a[1]%M)
 def edge(a,b):return tuple(sorted((mod(a),mod(b))))
 def nb(a):
  x,y=a;z=1 if (x+y)%2 else -1
  return [mod((x+1,y)),mod((x-1,y)),mod((x,y+1)),mod((x,y-1)),mod((x+1,y+z)),mod((x-1,y-z))]
 E={edge(a,b)for a in V for b in nb(a)}
 def typ(e):return 1 if e[0][0]==e[1][0]or e[0][1]==e[1][1]else 2
 side={e for e in E if typ(e)==1};diag=E-side;assert len(side)==2*N and len(diag)==N
 fs=[lambda a:(a[0]+1,a[1]+1),lambda a:(a[0]+1,a[1]-1),lambda a:(a[1],a[0]),lambda a:(-a[0],a[1]+1)]
 for f in fs:assert {edge(f(a),f(b))for a,b in E}==E and {edge(f(a),f(b))for a,b in side}==side
 for O in (side,diag):
  seen={next(iter(O))};q=deque(seen)
  while q:
   a,b=q.popleft()
   for f in fs:
    z=edge(f(a),f(b))
    if z not in seen:seen.add(z);q.append(z)
  assert seen==O
 types=Counter();counts=Counter();bad=Counter()
 for x,y in V:
  A=(x,y)
  if (x+y)%2==0:
   B=[mod((x,y-1)),mod((x+1,y-1))];typ0='tri'
   counts['tri_side',typ(edge(A,B[0]))]+=1;counts['tri_side',typ(edge(*B))]+=1;counts['tri_diag',typ(edge(A,B[1]))]+=1;counts['tri_BB',typ(edge(*B))]+=1
  else:
   B=[mod((x-1,y-1)),mod((x,y-1)),mod((x-1,y))];typ0='K4'
   for b in B:counts['K4_AB',typ(edge(A,b))]+=1
   for a,b in combinations(B,2):counts['K4_BB',typ(edge(a,b))]+=1
  assert all(edge(a,b)in E for a,b in combinations([A]+B,2))
  types[typ0]+=1
  if any((b[1],b[0])>=(y,x)for b in B):bad[typ0]+=1
 assert types=={'tri':N//2,'K4':N//2} and bad=={'tri':M//2,'K4':M}
 assert {(k,i):F(n,2*N if i==1 else N)for (k,i),n in counts.items()}=={('tri_side',1):F(1,2),('tri_diag',2):F(1,2),('tri_BB',1):F(1,4),('K4_AB',1):F(1,2),('K4_AB',2):F(1,2),('K4_BB',1):F(1,2),('K4_BB',2):F(1,2)}
 print('Independent checkerboard generator orbit and raw counts',M,N,types,bad)

# All-root triangle-only cover and unconditioned comparison incidence counts.
for M in (8,12):
 N=M*M;V=list(product(range(M),repeat=2))
 md=lambda p:(p[0]%M,p[1]%M)
 e=lambda a,b:tuple(sorted((md(a),md(b))))
 typ=lambda E:1 if E[0][0]==E[1][0]or E[0][1]==E[1][1]else 2
 T=Counter();bad=0;tri=Counter();k4=Counter();cov3=Counter();cov4=Counter()
 for x,y in V:
  A=(x,y);B=[md((x,y-1)),md((x+(1 if (x+y)%2==0 else -1),y-1))]
  assert typ(e(A,B[0]))==1 and typ(e(A,B[1]))==2 and typ(e(*B))==1
  T['side']+=2;T['diag']+=1;T['BB']+=1
  if any((b[1],b[0])>=(y,x)for b in B):bad+=1
  if (x+y)%2:
   V4=[md((x+i,y+j))for i,j in product((0,1),repeat=2)];cov4.update(V4);k4.update(e(a,b)for a,b in combinations(V4,2))
   for V3 in combinations(V4,3):cov3.update(V3);tri.update(e(a,b)for a,b in combinations(V3,2))
 assert T=={'side':2*N,'diag':N,'BB':N} and bad==M
 assert set(cov4.values())=={2}and set(k4.values())=={1} and len(k4)==3*N
 assert set(cov3.values())=={6}and set(tri.values())=={2}and len(tri)==3*N
 print('Actual all-root triangle-only & matched unconditioned covers exact',M)
