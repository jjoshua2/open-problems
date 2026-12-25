from collections import Counter
for n in [21,25]:
 S=sorted((i,j) for i in range(-2,3) for j in range(-2,3) if (i,j)!=(0,0) and (n==25 or abs(i)+abs(j)<4))
 counts=[]
 for sw in [0,1]:
  for sx in [-1,1]:
   for sy in [-1,1]:
    p=[S.index((sx*(y if sw else x),sy*(x if sw else y))) for x,y in S]
    unseen=set(range(n-1));cyc=[]
    while unseen:
     i=min(unseen);j=i;k=0
     while j in unseen:
      unseen.remove(j);k+=1;j=p[j]
     assert j==i;cyc.append(k)
    counts.append(len(cyc))
 print(n,counts,sum(2**c for c in counts)//8)
