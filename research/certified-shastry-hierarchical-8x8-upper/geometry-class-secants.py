from itertools import product,combinations
from collections import Counter
from fractions import Fraction as F
# actual orthogonal dimer pattern independent direct periodic construction.
def graph(L):
 N=set(product(range(L),repeat=2));nn=set();dd=set();tri=[]
 for x,y in N:
  for dx,dy in [(1,0),(0,1)]:nn.add(tuple(sorted(((x,y),((x+dx)%L,(y+dy)%L)))))
  if y%2==0:
   d=1 if x%2==0 else -1;a=(x,y);b=((x+1)%L,(y+d)%L);k=((x+1)%L,y);l=(x,(y+d)%L)
   dd.add(tuple(sorted((a,b))));tri.extend([(a,b,k),(a,b,l)])
 assert len(nn)==2*L*L and len(dd)==L*L//2 and len(tri)==L*L
 assert Counter(i for e in dd for i in e)==Counter({i:1 for i in N})
 # all dimer edges appear twice split-half, each NN edge once, each triangle third site once.
 assert Counter(tuple(sorted((a,b)))for a,b,c in tri)==Counter({e:2 for e in dd})
 assert Counter(tuple(sorted((x,z)))for a,b,z in tri for x in(a,b))==Counter({e:1 for e in nn})
 assert Counter(z for a,b,z in tri)==Counter({i:1 for i in N})
 return nn,dd
# previous source tile origins (x=0,y=1), new 8x8 tile; verify internal blocks and seams independently.
# Independent local candidate pattern from direct signed parity displacement rule (as verifier).
def coef(a,b):
 x,y=a;u,v=b
 if abs(x-u)+abs(y-v)==1:return 4
 if abs(x-u)==abs(y-v)==1:
  if x%2==0 and y%2==0 and(u-x,v-y)==(1,1):return 5
  if x%2==1 and y%2==1 and(u-x,v-y)==(-1,-1):return 5
  if x%2==1 and y%2==0 and(u-x,v-y)==(1,-1):return 5
  if x%2==0 and y%2==1 and(u-x,v-y)==(-1,1):return 5
 return 0
pts0=list(product(range(8),range(1,9)))
expected={tuple(sorted(((a[0]//4,(a[1]-1)//4,(a[0]%4)*4+(a[1]-1)%4),(b[0]//4,(b[1]-1)//4,(b[0]%4)*4+(b[1]-1)%4)))):coef(a,b)for a,b in combinations(pts0,2)if coef(a,b)}
for L in (16,24,32):
 nn,dd=graph(L);E={e:4 for e in nn}|{e:5 for e in dd}
 for tx,ty in product(range(L//8),repeat=2):
  pts={((8*tx+x)%L,(8*ty+y+1)%L):(x//4,y//4,(x%4)*4+y%4)for x,y in product(range(8),repeat=2)}
  internal=[(pts[a],pts[b],w)for (a,b),w in E.items()if a in pts and b in pts]
  assert {tuple(sorted((a,b))):w for a,b,w in internal}==expected
  count=Counter(w for a,b,w in internal);assert count=={4:112,5:24}
  byblock=Counter((a[:2],w)for a,b,w in internal if a[:2]==b[:2])
  assert all(byblock[(x,y),4]==24 and byblock[(x,y),5]==4 for x,y in product(range(2),repeat=2))
  assert sum(a[:2]!=b[:2]for a,b,w in internal)==24 
 print('PASS exact periodic graph triangle roles and tile',L)

U=F(-430736149,10**9);L=F(-4584783,10**7);J=F(4,5);floor=-F(3,8)-(J*J-F(1,2))*F(1,4);assert floor==F(-41,100)
assert U<floor;print('arbitrary pair product floor',floor,'gap',floor-U,'outside weight', (floor-U)/(floor-L))
for a in [F(1,2),F(65227935,10**8)]:
 E_nn=(U+F(3,8))/(J-a);D=L-J*E_nn;print('secant',a,'NN/site<=',E_nn,'dimer/site>=',D,'dimer singlet prob<=',F(1,4)-2*D)
