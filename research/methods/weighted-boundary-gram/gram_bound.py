from fractions import Fraction as F
from itertools import combinations
def degree_regular(V,edges):
 if not isinstance(V,int) or isinstance(V,bool) or V<3:raise ValueError("V")
 seen=set();deg=[0]*V
 for e in edges:
  if len(e)!=2 or any(not isinstance(x,int) or isinstance(x,bool) or not 0<=x<V for x in e):raise ValueError("edge")
  a,b=sorted(e)
  if a==b or (a,b)in seen:raise ValueError("duplicate or loop")
  seen.add((a,b));deg[a]+=1;deg[b]+=1
 if len(set(deg))!=1 or deg[0]<2:raise ValueError("requires simple regular graph d>=2")
 return deg[0]
def sqmin(n,b):
 q,z=divmod(b,n);return (n-z)*q*q+z*(q+1)**2
def certify(V,edges,f,event,r):
 d=degree_regular(V,edges)
 if not isinstance(f,int) or isinstance(f,bool) or not 0<f<V:raise ValueError("population")
 if event not in ("Df","D0") or (event=="D0"and 2*f!=V):raise ValueError("only full pairing or half filled no double")
 if not isinstance(r,(int,F)) or isinstance(r,bool) or r<1:raise ValueError("positive exact weight r>=1")
 r=F(r);m=2*(d-1)
 vals=[]
 for b in range((d*f)%2,d*min(f,V-f)+1,2):
  S=2*d*b-sqmin(f,b)-sqmin(V-f,b)
  if not 0<=S<=m*b:raise ValueError("invalid degree count")
  q,z=divmod(S,m)
  v=2*b+2*(q*r**(d-1)+(b-q-bool(z))*r**(-(d-1))+(r**(z-(d-1))if z else 0))
  vals.append((v,b))
 weighted,b=max(vals);uniform=4*d*min(f,V-f)
 return dict(weighted=weighted,cut=b,uniform=uniform,B=min(weighted,F(uniform)),strict=weighted<uniform)
def explicit_gram(rows,w):
 # A generic nonnegative rational M with cols indexed by nonempty positive w, no omitted row support.
 if not w or any(not isinstance(x,(F,int))or isinstance(x,bool)or x<=0 for x in w):raise ValueError("weights")
 c=[F(0)for _ in w]
 for row in rows:
  if any(not isinstance(i,int)or isinstance(i,bool)or not 0<=i<len(w)or not isinstance(a,(int,F))or isinstance(a,bool)or a<0 for i,a in row.items()):raise ValueError("majorant")
  z=sum(F(a)*w[i]for i,a in row.items())
  for i,a in row.items():c[i]+=F(a)*z
 return max(x/F(y)for x,y in zip(c,w))
if __name__=="__main__":
 V=64;E=[(i,j)for i,j in combinations(range(V),2)if min(abs(i%8-j%8),8-abs(i%8-j%8))+min(abs(i//8-j//8),8-abs(i//8-j//8))==1]
 for f,r in [(25,F(123,100)),(28,F(32,25)),(32,F(63,50))]:
  for event in (("Df","D0")if f==32 else ("Df",)):
   print(f,event,certify(V,E,f,event,r))
 assert certify(V,E,1,"Df",F(1))["B"]==16
 assert explicit_gram([{0:1,1:1},{0:1,2:1}],[2,1,1])==3
 for args in [(V,E+E[:1],32,"Df",1),(V,E[:-1],32,"Df",1),(V,E,28,"D0",1),(V,E,32,"Df",1.1),(V,E,32,"bad",1)]:
  try:certify(*args)
  except ValueError:pass
  else:raise AssertionError("failed rejection")
 print("5 fail-closed controls PASS")
