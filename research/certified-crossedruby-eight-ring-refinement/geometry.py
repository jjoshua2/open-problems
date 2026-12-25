from collections import Counter
from itertools import product
from fractions import Fraction as F
# independent 4×2 ring rectangle tiled on periodic triangular-center tori
dirs=((1,0),(0,1),(-1,1),(-1,0),(0,-1),(1,-1))
R=list(product(range(2),range(2)));R+= [(x+2,y)for x,y in R]
loc={r:i for i,r in enumerate(R)}
expected=set()
for (x,y),r in loc.items():
 for k,(u,v) in enumerate(dirs[:3]):
  if (x+u,y+v) in loc:expected.add((r,loc[x+u,y+v],k))
assert len(expected)==13
for X,Y in [(8,4),(12,6),(16,8)]:
 E=Counter()
 for x,y in product(range(X),range(Y)):
  for i in range(6):E[tuple(sorted(((x,y,i),(x,y,(i+1)%6))))]+=1
  for k,(u,v) in enumerate(dirs[:3]):
   xx,yy=(x+u)%X,(y+v)%Y
   for a,b in product((k,(k+1)%6),((k+3)%6,(k+4)%6)):
    E[tuple(sorted(((x,y,a),(xx,yy,b))))]+=1
 assert len(E)==18*X*Y and set(E.values())=={1}
 degree=Counter(x for e in E for x in e);assert len(degree)==6*X*Y and set(degree.values())=={6}
 for tx,ty in product(range(X//4),range(Y//2)):
  S={(4*tx+x,2*ty+y,i)for x,y,i in product(range(4),range(2),range(6))}
  E0=[e for e in E if e[0]in S and e[1]in S]
  assert len(E0)==100;ring=sum(e[0][:2]==e[1][:2]for e in E0);assert ring==48
  phys=set()
  for a,b in E0:
   if a[:2]==b[:2]:continue
   x=loc[a[0]-4*tx,a[1]-2*ty];y=loc[b[0]-4*tx,b[1]-2*ty];k=dirs.index((b[0]-a[0],b[1]-a[1]))
   if k>=3:x,y,k=y,x,k-3
   phys.add((x,y,k))
  assert phys==expected
 print('PASS',X,Y,'all tiles 100 internal physical bonds and 44 crossing per tile allocation')
U=F(-1460048958,10**9);floor=F(-1436237197,10**9);prior=F(-1455386261,10**9)
print('gain',prior-U,'interring',U-floor,'per interring bond',(U-floor)/2)
