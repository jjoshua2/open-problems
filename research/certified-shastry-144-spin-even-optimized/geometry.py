from itertools import product
from collections import Counter
import json
p='qmbl_shastry_even_frozen/'
w=json.load(open(p+'selected_integer.json'));g=w['graph'];coords=list(map(tuple,g['coords']))
# independent plaquette enumeration on compatible 12x12 tile and repeated 24x24 torus.
def graph(L):
 sides=[];dimers=[]
 def wrap(z):return z[0]%L,z[1]%L
 for x,y in product(range(L),repeat=2):
  for dx,dy in [(1,0),(0,1)]:
   sides.append(tuple(sorted(((x,y),wrap((x+dx,y+dy))))))
  if x%2==y%2==0:dimers.append(tuple(sorted(((x,y),wrap((x+1,y+1))))))
  if x%2==y%2==1:dimers.append(tuple(sorted((wrap((x+1,y)),wrap((x,y+1))))))
 assert len(set(sides))==2*L*L and len(set(dimers))==L*L//2
 assert Counter(v for e in dimers for v in e)==Counter({v:1 for v in product(range(L),repeat=2)})
 return [(a,b,4)for a,b in sides]+[(a,b,5)for a,b in dimers]
# Physical origin y=1 for tile placement; shifted y-coordinate wraps.
def loc(v):
 x,y=v; y=(y-1)%24
 return (x//12,y//12),(x%12,y%12+1)
inner=[];outer=0
for a,b,J in graph(24):
 A,c=loc(a);B,d=loc(b)
 if A==B==(0,0):inner.append((c,d,J))
 elif A==(0,0) or B==(0,0):outer+=1
assert len(inner)==324 and outer==72
assert Counter(J for _,_,J in inner)=={4:264,5:60}
# Convert from direct site pairs into witness block ordering links.
blocks={c:i for i,c in enumerate(coords)}
def block(v):x,y=v;return blocks[x//4,(y-1)//4],4*(x%4)+(y-1)%4
links=[];locs=0
for a,b,J in inner:
 i,u=block(a);j,v=block(b)
 if i==j:locs+=1
 elif i<j:links.append((i,j,u,v,J))
 else:links.append((j,i,v,u,J))
assert locs==252 and sorted(links)==sorted(map(tuple,g['links']))
assert len(links)==72 and g['crossing_bonds']==outer//2==36
print('direct 24x24 physical torus: tile324 internal (264 axial,60 dimers), 72 incident outer (36 allocated), 72 cross-block internal links')
print('exact independent Shastry dimer matching and witness geometry PASS')
