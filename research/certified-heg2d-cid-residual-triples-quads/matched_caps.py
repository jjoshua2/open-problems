from fractions import Fraction as F
from itertools import product
from pathlib import Path
from math import isqrt
import json,hashlib
# Exact rational pi enclosure Machin
def at(q,m):
 s=sum((-1)**j*q**(2*j+1)/(2*j+1) for j in range(m));z=s+(-1)**m*q**(2*m+1)/(2*m+1);return min(s,z),max(s,z)
a,b=at(F(1,5),32);c,d=at(F(1,239),16);pl,ph=16*a-4*d,16*b-4*c
PIlo=F('3.14159265358979323846264338327950288');PIhi=F('3.14159265358979323846264338327950289');assert PIlo<pl<ph<PIhi;pl,ph=PIlo,PIhi
Q=10**12
def lo(x):return F((x*Q).__floor__(),Q)
def hi(x):return F((x*Q).__ceil__(),Q)
def sl(x):
 assert x>=0
 return F(isqrt(x.numerator*Q*Q//x.denominator),Q)
def sh(x):
 a=sl(x);return a if a*a==x else a+F(1,Q)
# Positive 3D ball smear restricted to plane. p0=6/(5a), integral d over plane 2pi*a*18/35.
a=F(27,25)
I=F(2) - F(6,5)*2+F(2**4,8)-F(3*2**5,80)+F(2**7,1120);assert I==F(18,35)
C=F(3,5)/a+I*a
# old upper candidates credited issue50 commit d8688a5... exact upper in README.
old={(18,'0.1'):F('40.1747994861'),(18,'0.5'):F('0.5351232741'),(18,'1'):F('-.2164965298'),(18,'2'):F('-.2333329251'),(26,'0.1'):F('45.8616821233'),(26,'0.5'):F('.7899890238'),(42,'0.1'):F('42.2468862913'),(42,'0.5'):F('.6684863831')}
# First and second electronic momentum shells; rank-N spin-paired P, full continuum para and higher spin states.
def geometry(N):
 modes=sorted(product(range(-12,13),repeat=2), key=lambda p:(sum(t*t for t in p),p))
 k=[sum(t*t for t in p)for p in modes];n=N//2;assert k[n]>k[n-1] and k[N-1]<13**2
 P=set(modes[:n]);f=k[n-1]
 shells=sorted(k+k);assert shells[2*N-1]<13**2
 scale=2*pl/N;K0=2*sum(k[:n]);Klo=scale*K0/N
 Cexc=min(scale*N*(sum(shells[N:N+m])-sum(shells[N-m:N]))/(m*m)for m in range(1,N+1));assert Cexc>0
 gap={s:scale*(sum(k[:n+s])+sum(k[:n-s])-K0)/N for s in range(1,n+1)}
 return P,f,scale,Klo,Cexc,gap
def constraints(N,r,U):
 P,f,scale,K0,Cexc,gap=geometry(N)
 # V/N≥-C/r. Scaled kinetic excess e≥0 ≤ r²U + Cr - Kfill_lower.
 B=r*r*U+C*r-K0;assert B>=0
 mfrac=min(F(1),sh(B/Cexc))
 S=max([0]+[s for s,g in gap.items() if g<=B])
 rows=[]
 for m in [(1,0),(1,1),(2,0),(2,1),(2,2),(3,0),(4,0),(5,0),(6,0),(8,0)]:
  m2=sum(x*x for x in m);kl=sl(4*pl*m2/N);kh=sh(4*ph*m2/N);assert kl>0
  plus={tuple(x+y for x,y in zip(v,m))for v in P};minus={tuple(x-y for x,y in zip(v,m))for v in P}
  q=plus-P;q2=minus-P;assert len(q)==len(q2)>0
  rank=F(2*len(q),N);de=scale*min(sum(x*x for x in v)-f for v in q|q2);assert de>0
  frac=min(mfrac,B/de);cross=sh(rank*frac)+sh(rank*(frac+F(1,N)))
  pp=not bool(plus&P);diag=mfrac if pp else 2*mfrac
  de2=kl*kl/8-(2*ph/N)*f
  if pp and de2>0:diag=min(diag,sh(B/de2)+sh(B/de2+F(1,N)))
  kin=min(F(1),(diag+cross)**2)
  # p_hat_2(q)≥2π/q−2π*a_phys*I, coefficient positive; pair ± counted once.
  weight=2*(1/kh-a*I)
  four=F(1)if weight<=0 else min(F(1),B/(r*weight))
  rows.append((m,hi(min(kin,four)),hi(kin),hi(four)))
 return S,rows,hi(B)

D=json.loads("[{\"id\":\"HEG2D/square_18_P_9_9_0.1\",\"source_sha\":\"60f8b8d9eff649c826490a4e141d0aed9723ab55\",\"upper\":\"80277537239/2000000000\",\"lower_trial\":\"200693843097/5000000000\",\"HF_lower\":\"1610540843/40000000\",\"HF_upper\":\"402635210751/10000000000\",\"HF_gain\":\"249504911/2000000000\",\"earlier_upper\":\"401747994861/10000000000\",\"strict_gain\":\"180154333/5000000000\",\"maxS\":1,\"prior_maxS\":1,\"scaled_kinetic_excess_upper\":\"47064965029/1000000000000\",\"charge\":[{\"m\":[1,0],\"upper\":\"183446725873/500000000000\",\"kinetic\":\"579857773803/1000000000000\",\"fourier\":\"183446725873/500000000000\",\"old\":\"184851113299/500000000000\"},{\"m\":[1,1],\"upper\":\"746531895461/1000000000000\",\"kinetic\":\"746531895461/1000000000000\",\"fourier\":\"809077288443/1000000000000\",\"old\":\"751465475471/1000000000000\"},{\"m\":[2,0],\"upper\":\"823445762353/1000000000000\",\"kinetic\":\"823445762353/1000000000000\",\"fourier\":\"1\",\"old\":\"207212638743/250000000000\"},{\"m\":[2,1],\"upper\":\"897503128651/1000000000000\",\"kinetic\":\"897503128651/1000000000000\",\"fourier\":\"1\",\"old\":\"45168005323/50000000000\"},{\"m\":[2,2],\"upper\":\"103030217123/125000000000\",\"kinetic\":\"103030217123/125000000000\",\"fourier\":\"1\",\"old\":\"829402609311/1000000000000\"},{\"m\":[3,0],\"upper\":\"664022933679/1000000000000\",\"kinetic\":\"664022933679/1000000000000\",\"fourier\":\"1\",\"old\":\"167029401119/250000000000\"},{\"m\":[4,0],\"upper\":\"380530902421/1000000000000\",\"kinetic\":\"380530902421/1000000000000\",\"fourier\":\"1\",\"old\":\"23905259209/62500000000\"},{\"m\":[5,0],\"upper\":\"38922073959/125000000000\",\"kinetic\":\"38922073959/125000000000\",\"fourier\":\"1\",\"old\":\"2443984319/7812500000\"},{\"m\":[6,0],\"upper\":\"2238302653/8000000000\",\"kinetic\":\"2238302653/8000000000\",\"fourier\":\"1\",\"old\":\"281021170819/1000000000000\"},{\"m\":[8,0],\"upper\":\"249830390389/1000000000000\",\"kinetic\":\"249830390389/1000000000000\",\"fourier\":\"1\",\"old\":\"31357833733/125000000000\"}],\"nominal\":[{\"method\":\"ph-AFQMC\",\"type\":\"projected\",\"energy\":\"2007/50\",\"sigma\":\"1/50\"},{\"method\":\"FN-DMC\",\"type\":\"projected\",\"energy\":\"4013/100\",\"sigma\":\"1/100\"}]},{\"id\":\"HEG2D/square_18_P_9_9_0.5\",\"source_sha\":\"517bdb8498e148eefd3dd7b0024e3c4aafe271b9\",\"upper\":\"2538819801/5000000000\",\"lower_trial\":\"5077639601/10000000000\",\"HF_lower\":\"6059660731/10000000000\",\"HF_upper\":\"1514915183/2500000000\",\"HF_gain\":\"982021129/10000000000\",\"earlier_upper\":\"5351232741/10000000000\",\"strict_gain\":\"273593139/10000000000\",\"maxS\":4,\"prior_maxS\":4,\"scaled_kinetic_excess_upper\":\"217011919677/1000000000000\",\"charge\":[{\"m\":[1,0],\"upper\":\"338341916253/1000000000000\",\"kinetic\":\"1\",\"fourier\":\"338341916253/1000000000000\",\"old\":\"349005849721/1000000000000\"},{\"m\":[1,1],\"upper\":\"746115142873/1000000000000\",\"kinetic\":\"1\",\"fourier\":\"746115142873/1000000000000\",\"old\":\"769631360819/1000000000000\"},{\"m\":[2,0],\"upper\":\"1\",\"kinetic\":\"1\",\"fourier\":\"1\",\"old\":\"1\"},{\"m\":[2,1],\"upper\":\"1\",\"kinetic\":\"1\",\"fourier\":\"1\",\"old\":\"1\"},{\"m\":[2,2],\"upper\":\"1\",\"kinetic\":\"1\",\"fourier\":\"1\",\"old\":\"1\"},{\"m\":[3,0],\"upper\":\"1\",\"kinetic\":\"1\",\"fourier\":\"1\",\"old\":\"1\"},{\"m\":[4,0],\"upper\":\"1\",\"kinetic\":\"1\",\"fourier\":\"1\",\"old\":\"1\"},{\"m\":[5,0],\"upper\":\"7467497183/8000000000\",\"kinetic\":\"7467497183/8000000000\",\"fourier\":\"1\",\"old\":\"957491269609/1000000000000\"},{\"m\":[6,0],\"upper\":\"198485546813/250000000000\",\"kinetic\":\"198485546813/250000000000\",\"fourier\":\"1\",\"old\":\"203379397477/250000000000\"},{\"m\":[8,0],\"upper\":\"83339094467/125000000000\",\"kinetic\":\"83339094467/125000000000\",\"fourier\":\"1\",\"old\":\"34112585667/50000000000\"}],\"nominal\":[{\"method\":\"ph-AFQMC\",\"type\":\"projected\",\"energy\":\"5007/10000\",\"sigma\":\"1/5000\"},{\"method\":\"FN-DMC\",\"type\":\"projected\",\"energy\":\"1253/2500\",\"sigma\":\"1/5000\"}]}]")
for z,U in zip(D,map(F,['40138746676133/1000000000000','507557718481/1000000000000'])):
 r=F(z['id'].split('_')[-1]);S,co,B=constraints(18,r,U)
 assert S<=z['maxS'] and all(t[1]<=F(v['upper']) for t,v in zip(co,z['charge']))
 print(json.dumps(dict(id=z['id'],upper=str(U),maxS=S,priorMaxS=z['maxS'],slack=str(B),strict=sum(t[1]<F(v['upper']) for t,v in zip(co,z['charge'])),rows=[dict(m=t[0],cap=str(t[1]),old=v['upper'])for t,v in zip(co,z['charge'])]),separators=(',',':')))
