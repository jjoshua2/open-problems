import relax,build,itertools,sys
from collections import Counter
l=relax.square(6);d=l.distances()
for n in (3,4):
    c=Counter(tuple(int(x) for x in sorted(d[x,y] for x,y in itertools.combinations(s,2))) for s in build.cluster(l,d,n,8 if n==3 else 5)); print(n,sorted(c.items()))
