from itertools import product
from collections import Counter
masks=[m for m in range(256) if m.bit_count()==4]
perms=[[(r+s*i)%8 for i in range(8)] for r in range(8) for s in [-1,1]]
def cycs(p):
    seen=set();out=[]
    for i in range(8):
        if i in seen:continue
        j=i;c=0
        while j not in seen:seen.add(j);c+=1;j=p[j]
        out.append(c)
    return out
def fixed_occup(c,M):
    arr=[1]+[0]*M
    for x in c:
        for i in range(x,M+1):arr[i]+=arr[i-x]
    return sum(arr)
sums=[]
for M in [5,6,10,11]:
    x=sum(sum(sum(((m>>i)&1)<<p[i] for i in range(8))==m for m in masks)*fixed_occup(cycs(p),M) for p in perms)
    assert x%16==0
    sums.append(x//16)
print('Burnside full invariant cumulative M5,6,10,11:',sums)
assert sums[1]-sums[0]==7620 and sums[2]==192624 and sums[3]-sums[2]==139608
# Finite AP free-hopping max K: sum of four occupied one-particle levels
# 4(cos(pi/8)+cos(3pi/8)), K² =16+8sqrt2.
