# independent brute sign subset census of same scalar momentum-pair sectors
from itertools import product
from fractions import Fraction as F
from collections import Counter
allalpha=[F(0)]*57;census=0
for n in product(range(6),range(5),range(5),range(5),range(2)):
 if sum(n)!=13:continue
 census+=1;w=[j for j in range(5) for _ in range(n[j])]
 hist=[Counter(),Counter()]
 for mask in range(1<<13):
  E=sum((1 if mask>>i&1 else -1)*x for i,x in enumerate(w));hist[mask.bit_count()%2][E]+=1
 cc=[0,0]
 for d in range(57):
  for p in (0,1):cc[p]+=hist[p][-28+d]
  allalpha[d]=max(allalpha[d],F(max(cc),4096))
assert allalpha[0]==F(1,4096) and allalpha[-1]==1
print('census',census,'all57',list(map(str,allalpha)))
