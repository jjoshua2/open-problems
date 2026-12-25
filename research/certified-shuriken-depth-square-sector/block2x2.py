from pathlib import Path
# Load helper definitions without launching expensive previous pair screen.
exec(Path('seam.py').read_text().split('start=time.time();rows=')[0])
from functools import lru_cache
# same exact 4x5 seed and previously frozen pair coefficients, no new ED
vertical=json.load(open('seam_vertical_rows.json'))[0]
horizontal=json.load(open('seam_rows.json'))[0]
assert vertical['orientation']=='vertical' and horizontal['orientation']=='horizontal'
assert vertical['G'][0][0]==horizontal['G'][0][0]==norm**2
e0=F(vertical['H'][0][0],2*norm**2)
assert e0==F(horizontal['H'][0][0],2*norm**2)
# Build actual 8x10 graph and all interfaces from literal coordinates.
graph={}
from itertools import combinations
tiles=[[(x+8*i,y+4*j)for x,y in S]for j in range(2)for i in range(2)]
for a,b in combinations(range(4),2):
 E=[(i,j)for i,P in enumerate(tiles[a])for j,Q in enumerate(tiles[b])if adj(P,Q)]
 if E:graph[a,b]=E
assert set(graph)=={(0,1),(2,3),(0,2),(1,3)}
resp=[(0,1),(2,3),(0,2),(1,3)]
for edge in resp:
 row=horizontal if edge[1]-edge[0]==1 else vertical
 assert set(graph[edge])==set(map(tuple,row['seams']))
assert (1,2) not in graph
# All local real vectors O_i ψ, U norm exact. For triangle contributions each tile has exactly two operators at most.
@lru_cache(None)
def vec(label):
 return p if label is None else op(p,*label)
@lru_cache(None)
def gram(a,b):
 return int(vec(a)@vec(b))
def hermsign(label):return -1 if label[1]==1 else 1
def terms(edge):
 a,b=edge
 return [(1 if k!=1 else -1,((a,(i,k)),(b,(j,k))))for i,j in graph[edge]for k in range(3)]
# exact raw cross Hamiltonian between responses on different interfaces.
def cross(e,f):
 shared=set(e)&set(f)
 if len(shared)!=1:return 0
 ends=tuple(sorted(set(e)^set(f)))
 if ends not in graph:return 0
 total=0
 for (c,A),(s,B),(u,C) in product(terms(e),terms(ends),terms(f)):
  A=dict(A);B=dict(B);C=dict(C);v=c*s*u
  for k in range(4):
   a=A.get(k);b=B.get(k);q=C.get(k)
   if b is None:v*=gram(a,q)
   elif q is None:v*=gram(a,b)
   elif a is None:v*=hermsign(b)*gram(b,q)
   else:raise AssertionError('triple operator unexpected')
  total+=v
 return total
G=[[F(0) for _ in range(5)] for _ in range(5)];H=[[F(0) for _ in range(5)] for _ in range(5)]
G[0][0]=1;H[0][0]=4*e0
for i,e in enumerate(resp,1):
 row=horizontal if e[1]-e[0]==1 else vertical
 g=F(row['G'][1][1],norm**2);h=F(row['H'][1][1],norm**2)
 G[i][i]=g;H[i][i]=h+2*e0*g;H[0][i]=H[i][0]=g
 for j,f in enumerate(resp[:i-1],1):
  z=cross(e,f);assert cross(f,e)==z
  H[i][j]=H[j][i]=F(z,norm**4)
# Raw H crossing between responses on disjoint seam interfaces zero: at least2 tiles have a lone insertion.
# Shared-interface triangle terms above exact all graph edges.
# Generalized eigen proposal then integerization, exact final norm and H.
import scipy.linalg as sla
w=[100000, -11468, -11468, -10421, -10421] # frozen proposal
g=sum(w[i]*w[j]*G[i][j] for i,j in product(range(5),repeat=2));h=sum(w[i]*w[j]*H[i][j] for i,j in product(range(5),repeat=2));assert g>0
energy=h/(g*4*48)
out=dict(G=[[str(v)for v in row]for row in G],H=[[str(v)for v in row]for row in H],coeff=w,norm=str(g),Hraw=str(h),site=str(energy),graph={str(k):v for k,v in graph.items()})
print(json.dumps(out),float(energy));Path('block_rows.json').write_text(json.dumps(out,indent=2)+'\n')
