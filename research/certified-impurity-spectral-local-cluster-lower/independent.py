from fractions import Fraction as F
import json,math,ast,itertools,numpy as np
def author_data(s):
 for a in ast.parse(s).body:
  if isinstance(a,ast.Assign)and any(isinstance(t,ast.Name) and t.id=='DATA'for t in a.targets):
   return json.loads(ast.literal_eval(a.value.args[0]))
def word(m,ops):
 sign=1
 for p,create in reversed(ops):
  if bool(m>>p&1)==create:return None
  if (m&((1<<p)-1)).bit_count()%2:sign=-sign
  m^=1<<p
 return m,sign
def addword(A,ops,w):
 for m in range(len(A)):
  r=word(m,ops)
  if r:A[r[0]][m]+=w*r[1]
def mat(n):return [[F(0)for i in range(n)]for j in range(n)]
def chol(A,t):
 # Opposite elimination direction all pivots.
 M=[r[:]for r in A]; p=[]
 for i in range(len(M)):M[i][i]-=t
 for i in reversed(range(len(M))):
  d=M[i][i];assert d>0
  p.append(d)
  for j in range(i):
   for k in range(i):M[j][k]-=M[j][i]*M[i][k]/d
 return len(p)
def dimer(U,mu,b,t):
 # independent basis bath_dn,d_up,bath_up,d_dn (non-adjacent d_dn-b_dn)
 A=mat(16)
 for m in range(16):
  n=[m>>i&1 for i in range(4)]
  A[m][m]=-mu*(n[1]+n[3])+b*(n[0]+n[2])+U*n[1]*n[3]
 for i,j in [(1,2),(3,0)]:
  addword(A,[(i,True),(j,False)],t);addword(A,[(j,True),(i,False)],t)
 l=F(math.floor(np.linalg.eigvalsh(np.array(A,float))[0]*10**9)-2,10**9)
 assert chol(A,l)==16
 return l
def det3(M,n):
 if n==1:return M[0][0]
 if n==2:return M[0][0]*M[1][1]-M[0][1]*M[1][0]
 assert n==3
 return sum((-1 if sum(p[i]>p[j]for i in range(3)for j in range(i+1,3))%2 else 1)*math.prod(M[i][p[i]]for i in range(3))for p in itertools.permutations(range(3)))
def inertia(A,b,t):
 # Full rank-one/three Schur principal determinants via permutation expansion;
 # inertia by leading-minor signs, no LDL update used.
 if any(e==t for e,v in b):return None
 n=len(A);M=[[A[i][j]-(t if i==j else 0)-sum(v[i]*v[j]/(e-t)for e,v in b)for j in range(n)]for i in range(n)]
 D=[F(1)]+[det3(M,i)for i in range(1,n+1)]
 if 0 in D:return None
 return sum(e<t for e,v in b)+sum(x*y<0 for x,y in zip(D,D[1:]))
def spectral(A,b,scale,upper=False):
 # Check rank using exact independent determinants; approximate only proposal.
 n=len(A);H=np.zeros((n+len(b),n+len(b)))
 H[:n,:n]=np.array(A,float)
 for i,(e,v)in enumerate(b):
  H[n+i,n+i]=float(e);H[n+i,:n]=H[:n,n+i]=list(map(float,v))
 out=[]
 for i,x in enumerate(np.linalg.eigvalsh(H)):
  l=F(math.floor(x*scale)-2,scale)
  while (k:=inertia(A,b,l)) is None or k>i:l-=F(1,scale)
  if upper:
   u=F(math.ceil(x*scale)+2,scale)
   while (k:=inertia(A,b,u))is None or k<=i:u+=F(1,scale)
  out.append(l)
 return out
def SB(S):
 params=[(0,F(1),F(0),F(226147,10**6)),(0,F(2),F(0),F(5004155,10**7)),(0,F(864622,10**6),F(0),F(537946,10**6)),(7,F(3948872,10**6),F(3044212,10**6),F(394698,10**6))]
 for q,N,(j,mu,b,t)in zip(S,[(5,5),(5,5),(4,4),(6,5)],params):
  L=dimer(F(q['U']),mu,b,t);Bs=[]
  for spin in ['up','dn']:
   e0,raw=q['spins'][spin];assert all(w==0 for e,v,w in raw)
   baths=[(F(e)-(b if k==j else 0),[F(v)-(t if k==j else 0)])for k,(e,v,w)in enumerate(raw)]
   Bs.append(spectral([[F(e0)+mu]],baths,10**9,True))
  all_=L+sum(min(F(0),l)for B in Bs for l in B);fixed=L+sum(sum(B[:n])for B,n in zip(Bs,N))
  print(q['name'],'dimer',L,'all',all_,'fixed',fixed)
  assert all_==F({'SB-IMP_9':'-10.753791324','SB-DMFT-MT-HF_9':'-23.441888777','SB-DMFT-MT-AHF_9':'-14.038862982','SB-DMFT-MI_9':'-34.697292376'}[q['name']])
def local():
 # Exact DD + literal printed ordered SF + unordered PH. Independently check row envelope including optional self.
 A=mat(64);J=F(2,5)
 for m in range(64):
  u=[m>>(2*i)&1 for i in range(3)];d=[m>>(2*i+1)&1 for i in range(3)]
  A[m][m]=F(23,10)*sum(x*y for x,y in zip(u,d))+sum(F(3,2)*(u[i]*d[j]+d[i]*u[j])+F(11,10)*(u[i]*u[j]+d[i]*d[j])for i in range(3)for j in range(i))
 DD=[r[:]for r in A]
 for i,j in itertools.product(range(3),repeat=2):
  ops=[(2*i,True),(2*i+1,False),(2*j,False),(2*j+1,True)]
  addword(A,ops,J);addword(A,[(p,not c)for p,c in reversed(ops)],J)
 for i in range(3):
  for j in range(i):
   ops=[(2*i,True),(2*i+1,True),(2*j,False),(2*j+1,False)]
   addword(A,ops,-J);addword(A,[(p,not c)for p,c in reversed(ops)],-J)
 assert A==list(map(list,zip(*A)))
 floors=[F(1000)]*7
 for m in range(64):
  n=[m>>i&1 for i in range(6)]
  # row abs overbound independent of signs and optional m=m.
  pattern=[]
  for i in range(3):pattern.append((n[2*i],n[2*i+1]))
  off=2*J*sum(pattern[i] in ((1,0),(0,1)) and pattern[j]==pattern[i][::-1] for i in range(3)for j in range(i))+J*sum({pattern[i],pattern[j]}=={(0,0),(1,1)}for i in range(3)for j in range(i))
  self=2*J*sum(x+y==1 for x,y in pattern)
  assert abs(A[m][m]-DD[m][m])<=self
  assert sum(abs(A[m][k]) for k in range(64)if k!=m)<=off
  assert all(k.bit_count()==m.bit_count()or A[m][k]==0 for k in range(64))
  floors[m.bit_count()]=min(floors[m.bit_count()],DD[m][m]-off-self)
 assert floors==list(map(F,['0','-.8','-.9','.1','6.6','14.2','22.5']))
 print('local all 64 exact CAR robust floors',list(map(str,floors)))
 return floors
def TB(T):
 floors=local()
 for q in T:
  if 'SOC'in q['name']:
   assert any(v[0][0][2*(i*3+i)+1]!=0 for v in q['data'].values()for i in range(3))
   print(q['name'],'conditional excluded');continue
  for mu in [F(0),F(57,10)]:
   Bs=[]
   for key,(h,rows)in q['data'].items():
    assert not any(h[0][1::2]) and all(not any(r[1][0][1::2])for r in rows)
    A=[[F(h[0][2*(i*3+j)])+(mu if i==j else 0)for j in range(3)]for i in range(3)]
    assert A==list(map(list,zip(*A)))
    b=[(F(r[0][0][0]),[F(v)for v in r[1][0][::2]])for r in rows]
    Bs.append(spectral(A,b,10**8))
   g=sum(min(F(0),l)for B in Bs for l in B)
   c=min(l-mu*k for k,l in enumerate(floors))
   E=g+c-F(1,10**10)
   print(q['name'],mu,'robust',E)
   if mu:assert E==F({'TB-DMFT_9':'-116.6506686601','TB-DMFT_19':'-228.0471714201'}[q['name']])
if __name__=='__main__':
 import sys
 SB(author_data(open(sys.argv[1]).read()))
 TB(author_data(open(sys.argv[2]).read()))
