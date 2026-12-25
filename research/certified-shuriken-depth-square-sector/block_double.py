# Reuse exact block definitions and all first-order G/H algebra, don't run its float proposal.
exec(open('block2x2.py').read().split('# Generalized eigen proposal')[0])
# Add double response product across two disjoint horizontal interfaces.
double=[(0,1),(2,3)]
def two_terms(e,f):
 return [(c*s,dict(A+B))for(c,A),(s,B)in product(terms(e),terms(f))]
dt=two_terms(*double)
def mix(single):
 # Only H linking the two untouched sites can have a nonzero matrix element.
 ends=tuple(sorted(set(range(4))-set(single)))
 assert ends in graph
 total=0
 for (c,A),(s,B),(u,C)in product(terms(single),terms(ends),dt):
  A=dict(A);B=dict(B);v=c*s*u
  for k in range(4):
   a=A.get(k);b=B.get(k);q=C[k]
   if b is None:v*=gram(a,q)
   else:
    assert a is None
    v*=hermsign(b)*gram(b,q)
  total+=v
 return F(total,norm**4)
# Extend old matrices with one double response. G orthogonal to original/singles.
for row in G:row.append(F(0))
for row in H:row.append(F(0))
G.append([F(0)]*6);H.append([F(0)]*6)
gh=F(horizontal['G'][1][1],norm**2);hh=F(horizontal['H'][1][1],norm**2)
G[5][5]=gh*gh;H[5][5]=2*hh*gh
# H single vs same pair component = gh²; perpendicular triangle closure evaluated by exact grams.
for j,e in enumerate(resp,1):
 x=mix(e)
 if e in double:assert x==gh*gh
 H[j][5]=H[5][j]=x
import scipy.linalg as sla
w=[100000, -11792, -11792, -10408, -10408, 1448] # frozen proposal
g=sum(w[i]*w[j]*G[i][j] for i,j in product(range(6),repeat=2));h=sum(w[i]*w[j]*H[i][j] for i,j in product(range(6),repeat=2));assert g>0
energy=h/(g*4*48)
out=dict(G=[[str(v)for v in row]for row in G],H=[[str(v)for v in row]for row in H],coeff=w,norm=str(g),Hraw=str(h),site=str(energy))
print(json.dumps(out),float(energy));Path('double_rows.json').write_text(json.dumps(out,indent=2)+'\n')
