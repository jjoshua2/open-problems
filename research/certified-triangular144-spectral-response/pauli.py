from collections import defaultdict, Counter
from itertools import product
from fractions import Fraction as F
from functools import lru_cache
def geometry(L):
 pts=list(product(range(L),repeat=2));idx={p:i for i,p in enumerate(pts)}
 directions=[(1,0),(0,1),(1,-1)]
 E=sorted(set(tuple(sorted((i,idx[((x+a)%L,(y+b)%L)])))for i,(x,y) in enumerate(pts)for a,b in directions))
 assert len(E)==3*L*L
 inc=[[]for p in pts]
 for i,j in E:inc[i].append((i,j));inc[j].append((i,j))
 assert all(len(e)==6 for e in inc)
 return pts,E,inc
def real_modes(pts,mode):
 if mode=='K':
  c=[2 if (x-y)%3==0 else -1 for x,y in pts]
  s=[(0,1,-1)[(x-y)%3] for x,y in pts]
 elif mode=='M':
  c=[2*(-1)**x for x,y in pts];s=[0 for p in pts]
 else:raise ValueError(mode)
 return c,s
def comm(a,b):
 x=dict(a);phase=0
 for i,j in b:
  k=x.get(i,0)
  if k==0:x[i]=j
  elif k==j:del x[i]
  else:
   phase+=(1 if (k,j) in ((1,2),(2,3),(3,1)) else 3);x[i]=6-k-j
 if phase%2==0:return None
 return tuple(sorted(x.items())),(1 if phase%4==1 else -1)
def build(mode,L=12,return_words=False):
 assert L%6==0
 pts,E,inc=geometry(L);N=len(pts);C,S=real_modes(pts,mode)
 active=[e for e in E if C[e[0]]!=C[e[1]] or S[e[0]]!=S[e[1]]]
 assert len(active)==(3*N if mode=='K' else 2*N)
 # physical J=i[H,O] = (df)/(4 sqrt(N))(Y_i X_j-X_i Y_j)
 # cos c=C/2, sin s=sqrt(3)S/2 for K; for M sin=0.
 def current(e):
  i,j=e;return [(((i,2),(j,1)),1),(((i,1),(j,2)),-1)]
 def h(e):
  i,j=e;return [((i,r),(j,r)) for r in [1,2,3]]
 def diff(e):
  i,j=e;return C[i]-C[j],S[i]-S[j]
 def d4(e,g):
  a,b=diff(e);c,d=diff(g);return a*c+3*b*d
 def neighbors(vs):return set(e for v in vs for e in inc[v])
 aset=set(active);out=defaultdict(int);naive=F(0);n=0
 for g in active:
  for b in neighbors(g):
   inner=defaultdict(int)
   for p in h(b):
    for q,w in current(g):
     z=comm(p,q)
     if z:inner[z[0]]+=z[1]*w
   for e in neighbors(set(g)|set(b))&aset:
    n+=1
    d=d4(e,g)
    # ||[C2e,[H4b,C2g]]|| <=4*2*3*2 =48, denom256N; exact triangle over real summed cross-current contributions.
    naive+=F(48*abs(d),256*N)
    if not d:continue
    for p,w in current(e):
     for q,v in inner.items():
      if not v:continue
      z=comm(p,q)
      if z:out[z[0]]-=4*d*z[1]*w*v
 out={p:a for p,a in out.items()if a}
 assert all(p and len(p)<=4 for p in out)
 caps=F(sum(abs(a)for a in out.values()),256*N)
 count=Counter(out.values())
 assert caps<=naive
 result={'mode':mode,'N':N,'active_edges':len(active),'all_edges':len(E),'triples':n,'coeff_groups':sorted(count.items()),'words':len(out),'M3_U':str(caps),'naive_U':str(naive)}
 return (result,out) if return_words else result
if __name__=='__main__':
 for m in ['K','M']:print(build(m))
