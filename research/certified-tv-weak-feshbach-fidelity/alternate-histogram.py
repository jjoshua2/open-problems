from itertools import product,combinations
from collections import Counter
from fractions import Fraction as F
L=6;N=36;ks=list(product(range(L),repeat=2));ix={x:i for i,x in enumerate(ks)};cos=[2,1,-1,-2,-1,1]
ep=[-cos[x]-cos[y]for x,y in ks];occ=[i for i in range(N)if ep[i]<0];un=[i for i in range(N)if i not in occ]
def w(a,i):return cos[(ks[a][0]-ks[i][0])%L]+cos[(ks[a][1]-ks[i][1])%L]
def tot(a,b):return tuple((x+y)%L for x,y in zip(ks[a],ks[b]))
diag=sum(4-w(i,j)for i,j in combinations(occ,2));hist=Counter();num=0
for i,j in combinations(occ,2):
 for a,b in combinations(un,2):
  if tot(a,b)!=tot(i,j):continue
  z=w(a,i)-w(b,i)
  if z:hist[ep[a]+ep[b]-ep[i]-ep[j]]+=z*z;num+=1
assert diag==240 and sum(hist.values())==4500 and num==542
print('independent antisymmetric matrix element histogram',dict(sorted(hist.items())), 'diagonal',diag,'nonzero excitations',num)
