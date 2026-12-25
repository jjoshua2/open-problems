from fractions import Fraction as F
from itertools import combinations,product
import json
D=json.load(open('transfer-input.json'));R=json.load(open('rows.json'))
L={int(x.split(',')[0].split('_')[-1]):F(x.split(',')[1]) for x in D['lower_csv'] if x.startswith('tV/square_64_P_32_')}
L[0]=-F(791053391,10**9)
U={int(x.split('|')[1].strip().split('_')[-1]):F(x.split('|')[2].strip().split('=')[0].strip().replace('−','-')) for x in D['upper_rows'] if x.startswith('| tV/square_64_P_32_') and 'historical' not in x}
def vertices(h):
 out=set()
 for (a,b,c),(d,e,f) in combinations(h,2):
  det=a*e-b*d
  if det:
   x=(c*e-b*f)/det;y=(a*f-c*d)/det
   if all(k*x+l*y<=m for k,l,m in h):out.add((x,y))
 return out
def ext(q,V,E):
 Cmin=min(x for x,y in q);Cmax=max(x for x,y in q);pmin=min(y for x,y in q);pmax=max(y for x,y in q)
 return dict(Clo=Cmin,Chi=Cmax,checker_lo=pmin,checker_hi=pmax,nonchecker_lo=1-pmax,uniform_lo=max(F(0),min(y+2*x-1 for x,y in q)),uniform_hi=min(F(1),max(y+2*x-1 for x,y in q)),negativity_lo=max(F(0),-E/4+F(V-2,4)*(Cmin if V>=2 else Cmax)),kinetic_magnitude_lo=-E+V*Cmin)
for r in R:
 V=r['V'];E=U[V];q=F(r['qbase']);assert F(r['E_upper'])==E and F(r['L_exact'])==L[V]
 # exact q is one dyadic bisection cell below root, monotone on [0,1]
 assert (-E+(F(V,2)-1)*q)**2>4*q and -E+(F(V,2)-1)*q>=0
 q1=q+F(1,2**45);assert (-E+(F(V,2)-1)*q1)**2<=4*q1
 cL=max([F(0),q/2]+[(v0-E)/(v-V)for v,v0 in L.items()if v>V])
 # Universal fixed-half-filling C≤1, not .5; tighter exact secants all <.5,
 # so original author's extra .5 rectangle is redundant, and not presumed universal.
 cU=min([F(1)]+[(E-v0)/(V-v)for v,v0 in L.items()if v<V]);assert cU<F(1,2)
 h=[(-F(1),F(0),-cL),(F(1),F(0),cU),(F(0),-F(1),F(0)),(F(0),F(1),1-q),(-F(2),-F(1),-F(1)),(F(1),F(1),F(1))]
 p=vertices(h);assert p=={tuple(map(F,z))for z in r['prior_vertices']}
 e=ext(p,V,E);assert e=={k:F(v)for k,v in r['old'].items()}
 for x in D['new']:
  v,w,l=map(F,[x['V'],x['W'],x['site_lower']]);h.append((V-v,-w,E-l))
 P=vertices(h);assert P=={tuple(map(F,z))for z in r['new_vertices']}
 assert ext(P,V,E)=={k:F(v)for k,v in r['new'].items()}
 print('V',V,'all independent exact halfplane intersections, local physical extrema PASS')
# independently enumerate checker and uniform parity and Kp norm via literal determinant two-mode
# sign parity strictly between endpoints; full exact 16x16 characteristic eigen polynomial.
import sympy as S
K=S.zeros(16)
for x in range(16):
 for i,j in [(0,1),(0,2),(1,3),(2,3)]:
  if ((x>>i)^(x>>j))&1:
   s=(-1)**((x&((1<<j)-(1<<(i+1)))).bit_count())
   K[x^(1<<i)^(1<<j),x]-=s
assert K==K.T and all(K[i,j]==0 for i,j in product([6,9],repeat=2))
M=4*S.eye(16)-K*K;assert all(c>=0 for c in (-M).charpoly().all_coeffs())
for x in range(16):
 b=[(x>>i)&1 for i in range(4)];m=sum(b[i]==b[j]for i,j in [(0,1),(0,2),(1,3),(2,3)])
 assert int(x in [6,9])+F(m,2)==1+int(x in [0,15])
print('independent exact local Kp norm and checker parity PASS')
