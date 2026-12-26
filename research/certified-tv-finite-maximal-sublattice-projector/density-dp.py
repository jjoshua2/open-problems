# exact finite 6x6 P, 13 occupied, min occupied bonds conditional stagger imbalance
M=64;pop=[s.bit_count() for s in range(M)];h=[(s&((s<<1|s>>5)&63)).bit_count() for s in range(M)]
imb=[(s&21).bit_count()-(s&42).bit_count() for s in range(M)]
out={}
for a in range(M):
 dp={(a,pop[a],imb[a]):h[a]}
 for y in range(1,6):
  nd={}
  for (p,n,z),e in dp.items():
   for s in range(M):
    if n+pop[s]>13 or n+pop[s]+6*(5-y)<13:continue
    k=(s,n+pop[s],z+(-1)**y*imb[s]);v=e+h[s]+(p&s).bit_count()
    if v<nd.get(k,100):nd[k]=v
  dp=nd
 for(p,n,z),e in dp.items():
  if n==13:out[z]=min(out.get(z,100),e+(p&a).bit_count())
print(sorted(out.items()))
