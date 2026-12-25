from itertools import product,combinations
basis=[(-1,-1),(-1,1),(1,1),(1,-1),(0,-2),(2,0)]
def site(p):
 x,y=p;return (x%2==1 and y%2==1) or (x%4,y%4) in [(0,2),(2,0)]
def adj(p,q):
 x,y=p;u,v=q;r=(x-u)**2+(y-v)**2
 return int(r==2 or (r==4 and x%2 and u%2 and (x+1)//4==(u+1)//4 and (y+1)//4==(v+1)//4))
def nbr(p):
 x,y=p;N=[(x+dx,y+dy)for dx,dy in product(range(-2,3),repeat=2)if site((x+dx,y+dy)) and adj(p,(x+dx,y+dy))]
 assert len(N)==4
 return N
def norm(S):
 x=4*(min(p[0]for p in S)//4);y=4*(min(p[1]for p in S)//4)
 return tuple(sorted((a-x,b-y)for a,b in S))
def patterns(Nmax):
 from collections import defaultdict
 from itertools import permutations
 sets={norm([p])for p in basis}
 for N in range(2,Nmax+1):
  sets={norm(set(S)|{q})for S in sets for p in S for q in nbr(p) if q not in S}
  E=list(combinations(range(N),2));pats=set()
  for S in sets:
   m=[[adj(p,q)for q in S]for p in S];color=list(map(sum,m));bins=[[i for i in range(N)if color[i]==c]for c in sorted(set(color))]
   pats.add(min(tuple(m[p[i]][p[j]]for i,j in E)for v in product(*(permutations(b)for b in bins))for p in [sum(v,())]))
  yield N,sets,E,pats
