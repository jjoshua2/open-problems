from independent import F,np,math,itertools
from independent_tetramer import split
import ast,json,sys,re
from collections import defaultdict
def literal(s,key):
 for a in ast.parse(s).body:
  if isinstance(a,ast.Assign) and any(isinstance(t,ast.Name)and t.id==key for t in a.targets):
   return json.loads(ast.literal_eval(a.value.args[0]))
 raise ValueError(key)
def exterior(V):
 # wedge columns sequentially on right, with sign for occupied rows above new row.
 C={0:1}
 for j in range(len(V[0])):
  D=defaultdict(int)
  for x,c in C.items():
   for i,row in enumerate(V):
    if x>>i&1:continue
    D[x|1<<i]+=c*row[j]*(-1 if (x>>(i+1)).bit_count()%2 else 1)
  C=dict(D)
 assert len(C)==math.comb(len(V),len(V[0]))
 return C
def moments(q,spin,V):
 e0,b=q['spins'][spin];assert len(V)==len(b)+1 and not any(w for e,v,w in b)
 C=exterior(V);G=[0,0];M=[[F(),F()],[F(),F()]]
 # independent diagonal and literal unordered-bond sign by intermediate occupation.
 for x,c in C.items():
  a=x&1;G[a]+=c*c
  energy=F(e0)*a+sum(F(e)*(x>>(j+1)&1)for j,(e,v,w)in enumerate(b))
  M[a][a]+=energy*c*c
  for j,(e,v,w)in enumerate(b,1):
   if a or not x>>j&1:continue
   y=x^1^(1<<j);sign=(-1)**((x&((1<<j)-2)).bit_count())
   h=F(v)*sign*C[y]*c
   M[0][1]+=h;M[1][0]+=h
 return G,M
def upper(S,W):
 out=[]
 for q,w,N in zip(S,W,[(5,5),(5,5),(4,4),(6,5)]):
  assert w['name']==q['name'] and [len(V[0])for V in w['q']]==list(N)
  (G,M),(H,Q)=[moments(q,s,V)for s,V in zip(['up','dn'],w['q'])]
  c=w['c'];assert len(c)==4 and all(type(x)is int for x in c) and all(g>0 for g in G+H)
  den=sum(c[2*a+b]**2*G[a]*H[b]for a,b in itertools.product(range(2),repeat=2))
  # exact sum diagonal energy, offdiagonal terms twice, no author tensor contraction loop.
  num=F(q['U'])*c[3]**2*G[1]*H[1]
  num+=sum(c[2*a+b]**2*(M[a][a]*H[b]+G[a]*Q[b][b])for a,b in itertools.product(range(2),repeat=2))
  num+=2*M[0][1]*sum(c[b]*c[2+b]*H[b]for b in range(2))
  num+=2*Q[0][1]*sum(c[2*a]*c[2*a+1]*G[a]for a in range(2))
  E=num/den;U=F(-(-E.numerator*10**9//E.denominator),10**9)
  out.append(U);print(q['name'],'raw',E,'upper',U)
 return out
def simplex(r):
 # independent coordinates occupancy N and doublon D, halfplanes.
 forms={'N':(F(0),F(1),F(0)),'P2':(F(0),F(0),F(1)),'P1':(F(0),F(1),F(-2)),'P0':(F(1),F(-1),F(1))}
 C=[]
 for k,(c,x,y)in forms.items():
  lo,hi=r[k];C.extend([(x,y,hi-c),(-x,-y,c-lo)])
 pts=[]
 for A,B in itertools.combinations(C,2):
  a,b,c=A;d,e,f=B;det=a*e-b*d
  if det:
   x=(c*e-b*f)/det;y=(a*f-c*d)/det
   if all(a*x+b*y<=c for a,b,c in C):pts.append((x,y))
 assert pts
 return {k:[min(c+a*x+b*y for x,y in pts),max(c+a*x+b*y for x,y in pts)]for k,(c,a,b)in forms.items()}
def probes(S,P,U,log):
 from copy import deepcopy
 Is=[(0,4,5),(0,3,5),(0,3,4),(2,7,4)]
 expected={(a,k,F(g)):(F(l),F(v))for a,k,g,l,v in re.findall(r'^(\S+) (P0|P1|P2|N) g (\S+) Lpert (\S+) directed secant (\S+)',log,re.M)}
 results=[];N=[(5,5),(5,5),(4,4),(6,5)];nonwins=0
 for q,n,I,u,p in zip(S,N,Is,U,P):
  r={}
  for kind,xs in p.items():
   ends=[]
   for g,v in xs:
    g=F(g);mu,*v=map(lambda z:F(str(z)),v);b,t=v[:3],v[3:]
    # audit polynomial at all four occupation tuples.
    delta={'P0':(-g,g,g),'P1':(g,-2*g,F(0)),'P2':(F(0),g,F(0)),'N':(g,F(0),F(0))}[kind]
    de,dU,const=delta
    for a,c in itertools.product(range(2),repeat=2):
     assert de*(a+c)+dU*a*c+const==g*{'P0':(1-a)*(1-c),'P1':a+c-2*a*c,'P2':a*c,'N':a+c}[kind]
    h=deepcopy(q);h['U']=F(h['U'])+dU
    for s in h['spins']:h['spins'][s][0]=F(h['spins'][s][0])+de
    E=split(h,n,I,mu,b,t)[1]+const;v=(E-u)/g
    assert (E,v)==expected[(q['name'],kind,g)]
    ends.append(v)
    print(q['name'],kind,g,E,v)
   assert xs[0][0]>0>xs[1][0]
   hi=F(2 if kind=='N'else 1);nonwins+=int(ends[0]<=0)+int(ends[1]>=hi)
   r[kind]=[max(F(0),ends[0]),min(hi,ends[1])]
  refined=simplex(r);results.append(refined);print('REFINED',q['name'],{k:list(map(str,v))for k,v in refined.items()})
 assert len(expected)==32 and nonwins==5
 print('five spectral nonwins retained')
 x,y=results[3],results[2];assert x['P1'][0]-y['P1'][1]==F(9621333,200000000)
 assert y['P0'][0]-x['P0'][1]==F(141204309,4000000000)
 assert 1-x['P1'][0]==F('.052217102')and 1-y['P1'][1]==F('.100323767')
 print('contrasts exact')
if __name__=='__main__':
 s,w,l=[open(p).read()for p in sys.argv[1:4]]
 S=literal(s,'DATA');assert S==literal(w,'DATA')
 U=upper(S,literal(s,'WIT'))
 probes(S,literal(w,'P'),U,l)
