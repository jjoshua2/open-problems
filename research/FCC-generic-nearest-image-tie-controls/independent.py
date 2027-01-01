from itertools import product,permutations
import json
# Different definition: conventional FCC cosets with all nearest ordinary images in each coordinate.
COS=((0,0,0),(0,10,10),(10,0,10),(10,10,0))
TR=((20,0,0),(-20,0,0),(0,20,0),(0,0,-20),(10,10,0),(10,0,-10),(0,-10,10),(-10,-10,0))
def norm(a): return sum(h*h for h in a)
def center(a): return tuple((h+10)%20-10 for h in a)
def candidate(a,legacy=False):
 c=center(a)
 rank=sorted(range(3),key=lambda h:(abs(c[h]),h))
 if abs(c[rank[1]])+abs(c[rank[2]])<=10:return c
 return tuple(h-((10 if h>=0 else -10) if (abs(h)>abs(c[rank[0]]) if legacy else i in rank[1:]) else 0) for i,h in enumerate(c))
def coset_oracle(a):
 a=center(a); best=[]
 for off in COS:
  per_axis=[]
  for h,o in zip(a,off):
   values={h-o-20*k for k in range(-2,3)}
   m=min(x*x for x in values)
   per_axis.append(tuple(x for x in values if x*x==m))
  best.extend(product(*per_axis))
 d=min(map(norm,best));return d,len({v for v in best if norm(v)==d})
def run():
 n=sym=trans=multi=inside=ofail=ospur=check=0
 for a in product(range(-10,11),repeat=3):
  v=candidate(a); d=norm(v); old=norm(candidate(a,True)); m,c=coset_oracle(a)
  assert d==m and (c==1 or d>=50), (a,v,d,m,c)
  shift=tuple(x-y for x,y in zip(a,v));assert all(t%10==0 for t in shift) and sum(t//10 for t in shift)%2==0
  n+=1;multi+=c>1;inside+=d<50;ofail+=old!=d;ospur+=old<50<=d;check+=d
  for p in permutations(range(3)):
   for signs in product((-1,1),repeat=3):
    b=tuple(a[p[h]]*signs[h] for h in range(3));assert norm(candidate(b))==d;sym+=1
  for t in TR:
   assert norm(candidate(tuple(x+y for x,y in zip(a,t))))==d;trans+=1
 assert norm(candidate((8,4,4),True))==36 and norm(candidate((8,4,4)))==56
 assert norm(candidate((6,6,6),True))==108 and norm(candidate((6,6,6)))==68
 print(json.dumps(dict(points=n,signed_permutations=sym,translations=trans,nearest_multi=multi,strict_inside=inside,legacy_fail=ofail,legacy_spurious_inside=ospur,dist_checksum=check,fixed_controls=2),sort_keys=True))
if __name__=='__main__':run()
