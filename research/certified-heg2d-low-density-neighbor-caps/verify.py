from fractions import Fraction as F
from itertools import product,combinations
from math import factorial,isqrt
from pathlib import Path
import json,hashlib
def at(x,n):
 a=sum((-1)**i*x**(2*i+1)/(2*i+1)for i in range(n));b=a+(-1)**n*x**(2*n+1)/(2*n+1);return min(a,b),max(a,b)
a,b=at(F(1,5),24);c,d=at(F(1,239),12);pl,ph=16*a-4*d,16*b-4*c

from functools import lru_cache
from math import isqrt,comb,factorial
from collections import Counter
from itertools import combinations,product
def up(x,S=10**12):return F(-((-x.numerator*S)//x.denominator),S)
def low(x,S=10**12):return F(x.numerator*S//x.denominator,S)
def sq(x,S=10**14):
 l=isqrt(x.numerator*S*S//x.denominator);return F(l,S),F(l if F(l*l,S*S)==x else l+1,S)
s3l,s3h=sq(F(3))
def a_bounds(g):
 return sq(pl if g=='square'else 2*pl/s3h)[0],sq(ph if g=='square'else 2*ph/s3l)[1]
def Q(g,k,rec=False):
 i,j=k
 if g=='square':return F(i*i+j*j)
 return F(4,3)*(i*i-i*j+j*j) if rec else F(i*i+i*j+j*j)
def ee(z):
 x=low(pl*z,10**8);return up(1/sum(x**i/factorial(i)for i in range(32)),10**30)
def erfc_over_r(z):
 base=ee(z)/(pl*z)*(1-F(1,2)/ph/z+F(3,4)/pl**2/z**2)
 if z<=4:
  n=81;assert ph*z<n
  ser=sum((-1)**k*(ph if k%2 else pl)**k*z**k/(factorial(k)*(2*k+1))for k in range(n+1))
  return min(base,1/sq(z)[0]-2*ser)
 return base
@lru_cache(None)
def Mad(g):
 area_lo=F(1)if g=='square'else s3l/2;area_hi=F(1)if g=='square'else s3h/2
 M=8
 re=Counter(Q(g,k)for k in product(range(-M,M+1),repeat=2)if any(k))
 ge=Counter(Q(g,k,True)for k in product(range(-M,M+1),repeat=2)if any(k))
 assert sum((3*pl/4)**i/factorial(i)for i in range(20))>10
 q=F(1,10);t=q**(2*M+3)
 tail=8*q**((M+1)**2)*(F(M+1)/(1-t)+t/(1-t)**2)
 # erfc/r upper prefactor ≤2 on omitted, both coefficient factors ≤1.
 E=-1-1/area_hi+sum(n*erfc_over_r(z)for z,n in re.items())/2+sum(n*erfc_over_r(z)for z,n in ge.items())/(2*area_lo)+4*tail
 assert E<0
 a0,a1=a_bounds(g);v=up(E/a1);print('Madelung',g,v,float(v));return v
# Exact primitive similarity sublattice criterion.
def compatible(g,N):
 for i in range(-2*N,2*N+1):
  for j in range(-2*N,2*N+1):
   if g=='square' and i*i+j*j==N:
    # basis multiplication by i+ij complex (norm N); columns same length orth and det N.
    x=(i,j);y=(-j,i)
    assert Q(g,x)==Q(g,y)==N and sum(a*b for a,b in zip(x,y))==0 and x[0]*y[1]-x[1]*y[0]==N
    return i,j
   if g=='triangular'and i*i+i*j+j*j==N:
    # multiply by i+j exp(iπ/3), second column (-j,i+j), lattice Gram exact.
    x=(i,j);y=(-j,i+j)
    assert Q(g,x)==Q(g,y)==N and 2*(x[0]*y[0]+x[1]*y[1])+x[0]*y[1]+x[1]*y[0]==N
    assert x[0]*y[1]-x[1]*y[0]==N
    return i,j
 return None
@lru_cache(None)
def hf(g,N,nu,nd):
 a0,a1=a_bounds(g);Llo=a0*sq(F(N))[0];Lhi=a1*sq(F(N))[1]
 box=20;ks=sorted((Q(g,k,True),k)for k in product(range(-box,box+1),repeat=2))
 assert ks[max(nu,nd)-1][0]<(box+1)**2 and nu+nd==N # reciprocal metric ≥ max coordinate²
 sh=sum(x[0]for x in ks[:nu])+sum(x[0]for x in ks[:nd])
 kl=low(2*pl**2*sh/(Lhi*Lhi*N));kh=up(2*ph**2*sh/(Llo*Llo*N))
 ex=F(0)
 for n in (nu,nd):
  cnt=Counter(Q(g,(x[1][0]-y[1][0],x[1][1]-y[1][1]),True)for x,y in combinations(ks[:n],2))
  ex+=sum(F(k)/sq(s)[1]for s,k in cnt.items())
 c=low(-Mad(g)/sq(F(N))[1]+Llo*ex/(ph*N*N))
 return kl,kh,c
# real-space close neighbor defect via positive 3D radial smearing, but 2D background compensation.
def D(a,b,w):
 y=b/a;assert 0<y<2
 pbb=F(6,5)-y*y/2+3*y**3/16-y**5/160;pss=1-y/4;t=abs(1-y)
 pbs=(F(3,4)*(1-t*t)-F(1,8)*(1-t**4)+y)/(2*y)
 v=(1/y-w*w*pbb-2*w*(1-w)*pbs-(1-w)**2*pss)/a
 assert v>0
 return v
def cost(a,w):
 return (F(1,2)+w*w/10)/a+a*(w*w*F(36,35)+2*w*(1-w)*F(6,5)+(1-w)**2*F(4,3))/2
assert cost(F(27,25),F(1))==F(8749,7875)
grid=[]
for b in map(lambda i:F(i,100),(10,25,40,50,60,75,100)):
 a=[]
 for j in range(70,201):
  for w in map(lambda i:F(i,4),range(5)):
   r=F(j,100)
   if b<2*r:a.append((r,w,cost(r,w),D(r,b,w)))
 grid.append((b,a))
def caps(c):
 res=[]
 for b,G in grid:
  base=2*(F(8749,7875)-c)/D(F(27,25),b,F(1))
  v,a,w=min((2*(k-c)/d,a,w)for a,w,k,d in G)
  assert v<=base and v>=0
  res.append(dict(b=str(b),baseline=str(up(base)),cap=str(up(v)),a=str(a),w=str(w),close_fraction=str(min(1,up(v)))))
 return res
# Exact absolutely convergent direct 2D lattice power sum upper.
@lru_cache(None)
def LatticePower(g,p,M=100):
 a0,a1=a_bounds(g);cnt=Counter(Q(g,k)for k in product(range(-M,M+1),repeat=2)if any(k))
 v=sum(n*up(1/(a0*sq(z)[0])**p,10**20)for z,n in cnt.items())
 fac=a0 if g=='square' else a0*s3l/2 # norm≥sqrt(3)/2 max
 tail=F(8,(p-2)*M**(p-2))/fac**p
 return up(v+tail,10**16)
K=12
coef=[F(comb(2*k,k)**2,16**k)for k in range(K+1)]
@lru_cache(None)
def mom(p,k):
 return F(factorial(k)*factorial(2*p+1),factorial(2*p+k+1))
@lru_cache(None)
def diffmom(p,k):
 return sum(comb(k,j)**2*mom(p,j)*mom(p,k-j)for j in range(k+1))
@lru_cache(None)
def coeffs(g,N,p):
 vals=[]
 for k in range(1,K+1):
  # remove same-label images exact scale N^(−k−1/2); using denominator sqrt upper gives lower removed factor.
  fact=F(1)if N is None else 1-1/(N**k*sq(F(N))[1])
  vals.append(coef[k]*diffmom(p,k)*LatticePower(g,2*k+1)*fact/2)
 # remainder all nonzero primitive vectors, omit positive self-image removal conservatively
 a0,_=a_bounds(g)
 return vals,coef[K]*diffmom(p,K)*LatticePower(g,2*K+1)/2
def trial(g,N,r,p,b):
 a0,a1=a_bounds(g);assert 2*b<a0
 v,t=coeffs(g,N,p)
 # c_{k} decreasing. E|X−Y|^(2k)<=2^(2(k-K)) E|X−Y|^(2K).
 q=(2*b/a0)**2
 tail=t*b**(2*K)*q/(1-q)
 return Mad(g)+F(p*(2*p+1),2*p-1)/(r*b*b)+sum(x*b**(2*k)for k,x in enumerate(v,1))+tail
W=[{"g":"square","N":113,"rs":"10","p":1,"b":"22/25"},{"g":"square","N":113,"rs":"20","p":2,"b":"22/25"},{"g":"square","N":113,"rs":"30","p":2,"b":"22/25"},{"g":"square","N":113,"rs":"40","p":2,"b":"22/25"},{"g":"square","N":113,"rs":"75","p":2,"b":"87/100"},{"g":"square","N":26,"rs":"10","p":1,"b":"22/25"},{"g":"square","N":26,"rs":"20","p":2,"b":"22/25"},{"g":"square","N":26,"rs":"30","p":2,"b":"22/25"},{"g":"square","N":26,"rs":"50","p":2,"b":"22/25"},{"g":"square","N":37,"rs":"10","p":1,"b":"22/25"},{"g":"square","N":37,"rs":"20","p":2,"b":"22/25"},{"g":"square","N":37,"rs":"30","p":2,"b":"22/25"},{"g":"square","N":37,"rs":"40","p":2,"b":"22/25"},{"g":"square","N":37,"rs":"75","p":2,"b":"22/25"},{"g":"square","N":58,"rs":"10","p":1,"b":"22/25"},{"g":"square","N":58,"rs":"20","p":2,"b":"22/25"},{"g":"square","N":58,"rs":"30","p":2,"b":"22/25"},{"g":"square","N":58,"rs":"50","p":2,"b":"22/25"},{"g":"square","N":74,"rs":"10","p":1,"b":"22/25"},{"g":"square","N":74,"rs":"20","p":2,"b":"22/25"},{"g":"square","N":74,"rs":"30","p":2,"b":"22/25"},{"g":"square","N":74,"rs":"50","p":2,"b":"22/25"},{"g":"square","N":90,"rs":"30","p":2,"b":"22/25"},{"g":"triangular","N":169,"rs":"30","p":2,"b":"19/20"},{"g":"triangular","N":16,"rs":"30","p":2,"b":"19/20"},{"g":"triangular","N":91,"rs":"30","p":2,"b":"19/20"},{"g":"triangular","N":91,"rs":"40","p":2,"b":"19/20"},{"g":"triangular","N":None,"rs":"10","p":1,"b":"19/20"},{"g":"triangular","N":None,"rs":"20","p":2,"b":"19/20"},{"g":"triangular","N":None,"rs":"30","p":2,"b":"19/20"},{"g":"triangular","N":None,"rs":"40","p":2,"b":"19/20"},{"g":"triangular","N":None,"rs":"50","p":2,"b":"19/20"},{"g":"triangular","N":None,"rs":"75","p":3,"b":"19/20"},{"g":"triangular","N":None,"rs":"100","p":3,"b":"47/50"},{"g":"triangular","N":None,"rs":"150","p":4,"b":"47/50"},{"g":"triangular","N":None,"rs":"200","p":5,"b":"19/20"}]
W={(w['g'],w['N'],F(w['rs'])):w for w in W}
def opttrial(g,N,r):
 w=W[g,N,r];p=w['p'];b=F(w['b'])
 return trial(g,N,r,p,b),p,b
# independent compact radial coefficient moments and kinetic via direct polynomial integration
for p in range(1,9):
 den=sum(F((-1)**j*comb(2*p,j),2*j+2)for j in range(2*p+1))
 kin=2*p*p*sum(F((-1)**j*comb(2*p-2,j),2*j+4)for j in range(2*p-1))/den
 assert kin==F(p*(2*p+1),2*p-1)
 for k in range(K+1):
  assert sum(F((-1)**j*comb(2*p,j),2*j+2*k+2)for j in range(2*p+1))/den==mom(p,k)
# alternate uniform ball-ball separation first moment from exact overlap density and sphere-shell/ball-shell.
h=[0,0,3,F(-9,4),0,F(3,16)]
assert sum(F(x)*F(2**(i+2),i+2)for i,x in enumerate(h))==F(36,35)
assert F(1)+F(3,5)/3==F(6,5)
assert F(4,3)==F(1,2)*F(2**3,3)
# Verify previous 2D HF source high density independently via known paired shell, not use MC.
SOURCES=[{"id":"HEG2D/square_113_P_113_0_10","N":113,"params":{"N_up":113,"N_dn":0,"rs":10,"twist":"Gamma"},"pin":"95dcce128189f962678b6a1399c5bf5bd3506ded","live":"95dcce128189f962678b6a1399c5bf5bd3506ded","lattice":"square","model":"HEG2D","boundary":"P","nominal":"-9.488045"},{"id":"HEG2D/square_113_P_113_0_20","N":113,"params":{"N_up":113,"N_dn":0,"rs":20,"twist":"Gamma"},"pin":"8c69eeb525b01e0999aa1a561067569f4588f519","live":"8c69eeb525b01e0999aa1a561067569f4588f519","lattice":"square","model":"HEG2D","boundary":"P","nominal":"-5.20139"},{"id":"HEG2D/square_113_P_113_0_30","N":113,"params":{"N_up":113,"N_dn":0,"rs":30,"twist":"Gamma"},"pin":"480cb38c8b3cb51d5fb96882e2de7b18bd924260","live":"480cb38c8b3cb51d5fb96882e2de7b18bd924260","lattice":"square","model":"HEG2D","boundary":"P","nominal":"-3.5958295"},{"id":"HEG2D/square_113_P_113_0_40","N":113,"params":{"N_up":113,"N_dn":0,"rs":40,"twist":"Gamma"},"pin":"d0c16f229bc44dd437da0a885bf15fea3a22cf31","live":"d0c16f229bc44dd437da0a885bf15fea3a22cf31","lattice":"square","model":"HEG2D","boundary":"P","nominal":"-2.7521715"},{"id":"HEG2D/square_113_P_113_0_75","N":113,"params":{"N_up":113,"N_dn":0,"rs":75,"twist":"Gamma"},"pin":"9be9f0a297620e530b201967f73dcdaa361c55e9","live":"9be9f0a297620e530b201967f73dcdaa361c55e9","lattice":"square","model":"HEG2D","boundary":"P","nominal":"-1.5169685"},{"id":"HEG2D/square_114_P_57_57_10","N":114,"params":{"N_up":57,"N_dn":57,"rs":10,"twist":"Gamma"},"pin":"e4d82a6a55872137d895db2418b21e60eb562515","live":"e4d82a6a55872137d895db2418b21e60eb562515","lattice":"square","model":"HEG2D","boundary":"P","nominal":"-9.60222"},{"id":"HEG2D/square_114_P_57_57_20","N":114,"params":{"N_up":57,"N_dn":57,"rs":20,"twist":"Gamma"},"pin":"c4e1fe7759a47166b4ca64881fda634a4584c2ba","live":"c4e1fe7759a47166b4ca64881fda634a4584c2ba","lattice":"square","model":"HEG2D","boundary":"P","nominal":"-5.22405"},{"id":"HEG2D/square_114_P_57_57_30","N":114,"params":{"N_up":57,"N_dn":57,"rs":30,"twist":"Gamma"},"pin":"436f7585a8218431b8ad57df8701e97033ba9af1","live":"436f7585a8218431b8ad57df8701e97033ba9af1","lattice":"square","model":"HEG2D","boundary":"P","nominal":"-3.607701"},{"id":"HEG2D/square_114_P_57_57_50","N":114,"params":{"N_up":57,"N_dn":57,"rs":50,"twist":"Gamma"},"pin":"421154452b11639bdceecc4fc3ce856ceab58aa0","live":"421154452b11639bdceecc4fc3ce856ceab58aa0","lattice":"square","model":"HEG2D","boundary":"P","nominal":"-2.239872"},{"id":"HEG2D/square_21_P_21_0_10","N":21,"params":{"N_up":21,"N_dn":0,"rs":10,"twist":"Gamma"},"pin":"c0b819bab186012f41db4544407cef416c7968a5","live":"c0b819bab186012f41db4544407cef416c7968a5","lattice":"square","model":"HEG2D","boundary":"P","nominal":"-1.7931417"},{"id":"HEG2D/square_21_P_21_0_20","N":21,"params":{"N_up":21,"N_dn":0,"rs":20,"twist":"Gamma"},"pin":"3b04de197421622938517036805d27ec952b66fe","live":"3b04de197421622938517036805d27ec952b66fe","lattice":"square","model":"HEG2D","boundary":"P","nominal":"-0.97558419"},{"id":"HEG2D/square_21_P_21_0_30","N":21,"params":{"N_up":21,"N_dn":0,"rs":30,"twist":"Gamma"},"pin":"e171f65ba8cbd8f3bcfd555db3f056b62b75e9cd","live":"e171f65ba8cbd8f3bcfd555db3f056b62b75e9cd","lattice":"square","model":"HEG2D","boundary":"P","nominal":"-0.67235973"},{"id":"HEG2D/square_21_P_21_0_40","N":21,"params":{"N_up":21,"N_dn":0,"rs":40,"twist":"Gamma"},"pin":"923f0ebcdc0188711fab62cc87bbc4d47614cba6","live":"923f0ebcdc0188711fab62cc87bbc4d47614cba6","lattice":"square","model":"HEG2D","boundary":"P","nominal":"-0.51371733"},{"id":"HEG2D/square_21_P_21_0_75","N":21,"params":{"N_up":21,"N_dn":0,"rs":75,"twist":"Gamma"},"pin":"2e73620774399928593a314d22090d876ea34ac2","live":"2e73620774399928593a314d22090d876ea34ac2","lattice":"square","model":"HEG2D","boundary":"P","nominal":"-0.282597"},{"id":"HEG2D/square_26_P_13_13_10","N":26,"params":{"N_up":13,"N_dn":13,"rs":10,"twist":"Gamma"},"pin":"3ea01be8a59db8607d8f4b8aa51ab4b952954ef3","live":"3ea01be8a59db8607d8f4b8aa51ab4b952954ef3","lattice":"square","model":"HEG2D","boundary":"P","nominal":"-2.2187425"},{"id":"HEG2D/square_26_P_13_13_20","N":26,"params":{"N_up":13,"N_dn":13,"rs":20,"twist":"Gamma"},"pin":"731501e899288e1c099dce92fcd99dc29b94060e","live":"731501e899288e1c099dce92fcd99dc29b94060e","lattice":"square","model":"HEG2D","boundary":"P","nominal":"-1.20209232"},{"id":"HEG2D/square_26_P_13_13_30","N":26,"params":{"N_up":13,"N_dn":13,"rs":30,"twist":"Gamma"},"pin":"3f9dacb43df49aaaa803d382a4cf3699ab04e725","live":"3f9dacb43df49aaaa803d382a4cf3699ab04e725","lattice":"square","model":"HEG2D","boundary":"P","nominal":"-0.82809688"},{"id":"HEG2D/square_26_P_13_13_50","N":26,"params":{"N_up":13,"N_dn":13,"rs":50,"twist":"Gamma"},"pin":"cdaf14faa55f8b86c6c5a7c5fb27fd16d58d6b43","live":"cdaf14faa55f8b86c6c5a7c5fb27fd16d58d6b43","lattice":"square","model":"HEG2D","boundary":"P","nominal":"-0.511134"},{"id":"HEG2D/square_37_P_37_0_10","N":37,"params":{"N_up":37,"N_dn":0,"rs":10,"twist":"Gamma"},"pin":"846c6d7975fc1f655d0d3129c19fa4735a189137","live":"846c6d7975fc1f655d0d3129c19fa4735a189137","lattice":"square","model":"HEG2D","boundary":"P","nominal":"-3.13172477"},{"id":"HEG2D/square_37_P_37_0_20","N":37,"params":{"N_up":37,"N_dn":0,"rs":20,"twist":"Gamma"},"pin":"d9a4338ea1de07b6511a4791be153e1b3753f0e0","live":"d9a4338ea1de07b6511a4791be153e1b3753f0e0","lattice":"square","model":"HEG2D","boundary":"P","nominal":"-1.71245805"},{"id":"HEG2D/square_37_P_37_0_30","N":37,"params":{"N_up":37,"N_dn":0,"rs":30,"twist":"Gamma"},"pin":"af035f609a1613291b43ca79b39ba9c48f7b160a","live":"af035f609a1613291b43ca79b39ba9c48f7b160a","lattice":"square","model":"HEG2D","boundary":"P","nominal":"-1.18064965"},{"id":"HEG2D/square_37_P_37_0_40","N":37,"params":{"N_up":37,"N_dn":0,"rs":40,"twist":"Gamma"},"pin":"f0311199b45494020328152790bd3baf67fb2fec","live":"f0311199b45494020328152790bd3baf67fb2fec","lattice":"square","model":"HEG2D","boundary":"P","nominal":"-0.9020045"},{"id":"HEG2D/square_37_P_37_0_75","N":37,"params":{"N_up":37,"N_dn":0,"rs":75,"twist":"Gamma"},"pin":"0812406ecb020d5fc380fe3a221929808ce10027","live":"0812406ecb020d5fc380fe3a221929808ce10027","lattice":"square","model":"HEG2D","boundary":"P","nominal":"-0.497206"},{"id":"HEG2D/square_42_P_21_21_10","N":42,"params":{"N_up":21,"N_dn":21,"rs":10,"twist":"Gamma"},"pin":"780270566dbec89e4e863f4925f97b37a77ddedc","live":"780270566dbec89e4e863f4925f97b37a77ddedc","lattice":"square","model":"HEG2D","boundary":"P","nominal":"-3.5885871"},{"id":"HEG2D/square_42_P_21_21_20","N":42,"params":{"N_up":21,"N_dn":21,"rs":20,"twist":"Gamma"},"pin":"aef1e82372c4c8507c8901c78278c4b43df738c1","live":"aef1e82372c4c8507c8901c78278c4b43df738c1","lattice":"square","model":"HEG2D","boundary":"P","nominal":"-1.94188302"},{"id":"HEG2D/square_42_P_21_21_30","N":42,"params":{"N_up":21,"N_dn":21,"rs":30,"twist":"Gamma"},"pin":"7617bbd11638d3a4585af254895abe0b97d8c3f2","live":"7617bbd11638d3a4585af254895abe0b97d8c3f2","lattice":"square","model":"HEG2D","boundary":"P","nominal":"-1.33731948"},{"id":"HEG2D/square_42_P_21_21_50","N":42,"params":{"N_up":21,"N_dn":21,"rs":50,"twist":"Gamma"},"pin":"7baedacd380dbd181494aa354459d123a2d30898","live":"7baedacd380dbd181494aa354459d123a2d30898","lattice":"square","model":"HEG2D","boundary":"P","nominal":"-0.825468"},{"id":"HEG2D/square_57_P_57_0_10","N":57,"params":{"N_up":57,"N_dn":0,"rs":10,"twist":"Gamma"},"pin":"6b968cb8a5992c980d4a6d31021d28017572ef41","live":"6b968cb8a5992c980d4a6d31021d28017572ef41","lattice":"square","model":"HEG2D","boundary":"P","nominal":"-4.803105"},{"id":"HEG2D/square_57_P_57_0_20","N":57,"params":{"N_up":57,"N_dn":0,"rs":20,"twist":"Gamma"},"pin":"ca23db8c6deb296b13f8027c8d9708d45c1a7af8","live":"ca23db8c6deb296b13f8027c8d9708d45c1a7af8","lattice":"square","model":"HEG2D","boundary":"P","nominal":"-2.632545"},{"id":"HEG2D/square_57_P_57_0_30","N":57,"params":{"N_up":57,"N_dn":0,"rs":30,"twist":"Gamma"},"pin":"b5ec35b94edee82900359e027f3f07c4929e0f89","live":"b5ec35b94edee82900359e027f3f07c4929e0f89","lattice":"square","model":"HEG2D","boundary":"P","nominal":"-1.819041"},{"id":"HEG2D/square_57_P_57_0_40","N":57,"params":{"N_up":57,"N_dn":0,"rs":40,"twist":"Gamma"},"pin":"e0bf1433f37077844068ee22ad67992d11e234af","live":"e0bf1433f37077844068ee22ad67992d11e234af","lattice":"square","model":"HEG2D","boundary":"P","nominal":"-1.3919685"},{"id":"HEG2D/square_57_P_57_0_75","N":57,"params":{"N_up":57,"N_dn":0,"rs":75,"twist":"Gamma"},"pin":"7d5fe1868fdccbcaa5e6d8823417a089b5caa123","live":"7d5fe1868fdccbcaa5e6d8823417a089b5caa123","lattice":"square","model":"HEG2D","boundary":"P","nominal":"-0.7679895"},{"id":"HEG2D/square_58_P_29_29_10","N":58,"params":{"N_up":29,"N_dn":29,"rs":10,"twist":"Gamma"},"pin":"43ce19b0a875361a449203814ea4385307943c37","live":"43ce19b0a875361a449203814ea4385307943c37","lattice":"square","model":"HEG2D","boundary":"P","nominal":"-4.96045"},{"id":"HEG2D/square_58_P_29_29_20","N":58,"params":{"N_up":29,"N_dn":29,"rs":20,"twist":"Gamma"},"pin":"23275df08acc34f1ef88ab9d32e7388360fc1eae","live":"23275df08acc34f1ef88ab9d32e7388360fc1eae","lattice":"square","model":"HEG2D","boundary":"P","nominal":"-2.68917"},{"id":"HEG2D/square_58_P_29_29_30","N":58,"params":{"N_up":29,"N_dn":29,"rs":30,"twist":"Gamma"},"pin":"17474644dbe10fcc3afc21365514318495c91ce3","live":"17474644dbe10fcc3afc21365514318495c91ce3","lattice":"square","model":"HEG2D","boundary":"P","nominal":"-1.854086"},{"id":"HEG2D/square_58_P_29_29_50","N":58,"params":{"N_up":29,"N_dn":29,"rs":50,"twist":"Gamma"},"pin":"a5f6e79b8c78685a424344d36093f058e02b7a28","live":"a5f6e79b8c78685a424344d36093f058e02b7a28","lattice":"square","model":"HEG2D","boundary":"P","nominal":"-1.146225"},{"id":"HEG2D/square_69_P_69_0_10","N":69,"params":{"N_up":69,"N_dn":0,"rs":10,"twist":"Gamma"},"pin":"ec85f1435b2509357fce581cd7366b4d161daa1a","live":"ec85f1435b2509357fce581cd7366b4d161daa1a","lattice":"square","model":"HEG2D","boundary":"P","nominal":"-5.80428"},{"id":"HEG2D/square_69_P_69_0_20","N":69,"params":{"N_up":69,"N_dn":0,"rs":20,"twist":"Gamma"},"pin":"43d01268c0a1cb60cbb7ba38c7dae8f8f97d3dbc","live":"43d01268c0a1cb60cbb7ba38c7dae8f8f97d3dbc","lattice":"square","model":"HEG2D","boundary":"P","nominal":"-3.179865"},{"id":"HEG2D/square_69_P_69_0_30","N":69,"params":{"N_up":69,"N_dn":0,"rs":30,"twist":"Gamma"},"pin":"438cc305a88d3a13eb5ee4880f9d8ef60183b429","live":"438cc305a88d3a13eb5ee4880f9d8ef60183b429","lattice":"square","model":"HEG2D","boundary":"P","nominal":"-2.1978225"},{"id":"HEG2D/square_69_P_69_0_40","N":69,"params":{"N_up":69,"N_dn":0,"rs":40,"twist":"Gamma"},"pin":"aca48ed25946564ad090fc6056291244d37f1a20","live":"aca48ed25946564ad090fc6056291244d37f1a20","lattice":"square","model":"HEG2D","boundary":"P","nominal":"-1.6819095"},{"id":"HEG2D/square_69_P_69_0_75","N":69,"params":{"N_up":69,"N_dn":0,"rs":75,"twist":"Gamma"},"pin":"3715b2a29f564f25990e04e3099c97ce6fea2b9a","live":"3715b2a29f564f25990e04e3099c97ce6fea2b9a","lattice":"square","model":"HEG2D","boundary":"P","nominal":"-0.9267045"},{"id":"HEG2D/square_74_P_37_37_10","N":74,"params":{"N_up":37,"N_dn":37,"rs":10,"twist":"Gamma"},"pin":"3a32f8869c291e51d9ed26ac124baead52edca5f","live":"3a32f8869c291e51d9ed26ac124baead52edca5f","lattice":"square","model":"HEG2D","boundary":"P","nominal":"-6.23746"},{"id":"HEG2D/square_74_P_37_37_20","N":74,"params":{"N_up":37,"N_dn":37,"rs":20,"twist":"Gamma"},"pin":"2303bc30be118ecc7d0401022742a81d018b8b03","live":"2303bc30be118ecc7d0401022742a81d018b8b03","lattice":"square","model":"HEG2D","boundary":"P","nominal":"-3.39253"},{"id":"HEG2D/square_74_P_37_37_30","N":74,"params":{"N_up":37,"N_dn":37,"rs":30,"twist":"Gamma"},"pin":"761e032e24a72f38a11309d52ded84e316c71bec","live":"761e032e24a72f38a11309d52ded84e316c71bec","lattice":"square","model":"HEG2D","boundary":"P","nominal":"-2.342988"},{"id":"HEG2D/square_74_P_37_37_50","N":74,"params":{"N_up":37,"N_dn":37,"rs":50,"twist":"Gamma"},"pin":"daf12e14496dbd7f5569ba0bcb49687263fdad7e","live":"daf12e14496dbd7f5569ba0bcb49687263fdad7e","lattice":"square","model":"HEG2D","boundary":"P","nominal":"-1.454137"},{"id":"HEG2D/square_90_P_45_45_30","N":90,"params":{"N_up":45,"N_dn":45,"rs":30,"twist":"Gamma"},"pin":"272658c2b3e5e2af0c4323484c81e1c9b337c55f","live":"272658c2b3e5e2af0c4323484c81e1c9b337c55f","lattice":"square","model":"HEG2D","boundary":"P","nominal":"-2.87271"},{"id":"HEG2D/triangular_169_P_169_0_30","N":169,"params":{"N_up":169,"N_dn":0,"rs":30,"twist":"Gamma"},"pin":"c4118a91289946c635eb0fa24bc31e53d1186821","live":"c4118a91289946c635eb0fa24bc31e53d1186821","lattice":"triangular","model":"HEG2D","boundary":"P","nominal":"-5.39461013"},{"id":"HEG2D/triangular_16_P_16_0_30","N":16,"params":{"N_up":16,"N_dn":0,"rs":30,"twist":"Gamma"},"pin":"788c400bcce90b5f69fbc236d712d143ca0f8eb8","live":"788c400bcce90b5f69fbc236d712d143ca0f8eb8","lattice":"triangular","model":"HEG2D","boundary":"P","nominal":"-0.51194176"},{"id":"HEG2D/triangular_91_P_91_0_30","N":91,"params":{"N_up":91,"N_dn":0,"rs":30,"twist":"Gamma"},"pin":"fcce5884a6e345a7bbf7501f558d629e776ecb11","live":"fcce5884a6e345a7bbf7501f558d629e776ecb11","lattice":"triangular","model":"HEG2D","boundary":"P","nominal":"-2.9068035178"},{"id":"HEG2D/triangular_91_P_91_0_40","N":91,"params":{"N_up":91,"N_dn":0,"rs":40,"twist":"Gamma"},"pin":"dc0f5f3fb0c870d4a85e34166b5c7e122248304d","live":"dc0f5f3fb0c870d4a85e34166b5c7e122248304d","lattice":"triangular","model":"HEG2D","boundary":"P","nominal":"-2.2242240657"}]
ANCHORS=[["HEG2D/square_113_P_113_0_10","-191087/2000000"],["HEG2D/square_113_P_113_0_20","-202941/4000000"],["HEG2D/square_113_P_113_0_30","-34533/1000000"],["HEG2D/square_113_P_113_0_40","-52217/2000000"],["HEG2D/square_113_P_113_0_5","-167379/1000000"],["HEG2D/square_113_P_113_0_75","-4409/312500"],["HEG2D/square_114_P_57_57_1","-107181/250000"],["HEG2D/square_114_P_57_57_10","-944703/9500000"],["HEG2D/square_114_P_57_57_20","-256463/5000000"],["HEG2D/square_114_P_57_57_30","-345749/10000000"],["HEG2D/square_114_P_57_57_5","-4424951/23750000"],["HEG2D/square_114_P_57_57_50","-20987/1000000"],["HEG2D/square_21_P_21_0_10","-2389/25000"],["HEG2D/square_21_P_21_0_20","-3551297/70000000"],["HEG2D/square_21_P_21_0_30","-345477/10000000"],["HEG2D/square_21_P_21_0_40","-130563/5000000"],["HEG2D/square_21_P_21_0_5","-83557/500000"],["HEG2D/square_21_P_21_0_75","-4409/312500"],["HEG2D/square_26_P_13_13_0.1","43512303/1000000"],["HEG2D/square_26_P_13_13_0.5","1043/3125"],["HEG2D/square_26_P_13_13_1","-204639/500000"],["HEG2D/square_26_P_13_13_10","-9437307/95000000"],["HEG2D/square_26_P_13_13_20","-256463/5000000"],["HEG2D/square_26_P_13_13_30","-345749/10000000"],["HEG2D/square_26_P_13_13_5","-8820733/47500000"],["HEG2D/square_26_P_13_13_50","-20987/1000000"],["HEG2D/square_37_P_37_0_10","-19123/200000"],["HEG2D/square_37_P_37_0_20","-1775813/35000000"],["HEG2D/square_37_P_37_0_30","-345377/10000000"],["HEG2D/square_37_P_37_0_40","-130549/5000000"],["HEG2D/square_37_P_37_0_5","-8369/50000"],["HEG2D/square_37_P_37_0_75","-4409/312500"],["HEG2D/square_42_P_21_21_0.1","20004513/500000"],["HEG2D/square_42_P_21_21_0.5","42333/200000"],["HEG2D/square_42_P_21_21_1","-27277/62500"],["HEG2D/square_42_P_21_21_10","-2362721/23750000"],["HEG2D/square_42_P_21_21_20","-256463/5000000"],["HEG2D/square_42_P_21_21_30","-345749/10000000"],["HEG2D/square_42_P_21_21_5","-1107683/5937500"],["HEG2D/square_42_P_21_21_50","-20987/1000000"],["HEG2D/square_57_P_57_0_10","-190969/2000000"],["HEG2D/square_57_P_57_0_20","-202899/4000000"],["HEG2D/square_57_P_57_0_30","-345313/10000000"],["HEG2D/square_57_P_57_0_40","-6527/250000"],["HEG2D/square_57_P_57_0_5","-167109/1000000"],["HEG2D/square_57_P_57_0_75","-4409/312500"],["HEG2D/square_58_P_29_29_1","-84841/200000"],["HEG2D/square_58_P_29_29_10","-18889541/190000000"],["HEG2D/square_58_P_29_29_20","-256463/5000000"],["HEG2D/square_58_P_29_29_30","-345749/10000000"],["HEG2D/square_58_P_29_29_5","-17686247/95000000"],["HEG2D/square_58_P_29_29_50","-20987/1000000"],["HEG2D/square_69_P_69_0_10","-6689647/70000000"],["HEG2D/square_69_P_69_0_20","-7103693/140000000"],["HEG2D/square_69_P_69_0_30","-86343/2500000"],["HEG2D/square_69_P_69_0_40","-261097/10000000"],["HEG2D/square_69_P_69_0_5","-167473/1000000"],["HEG2D/square_69_P_69_0_75","-4409/312500"],["HEG2D/square_74_P_37_37_1","-433033/1000000"],["HEG2D/square_74_P_37_37_10","-994651/10000000"],["HEG2D/square_74_P_37_37_20","-256463/5000000"],["HEG2D/square_74_P_37_37_30","-345749/10000000"],["HEG2D/square_74_P_37_37_5","-932249/5000000"],["HEG2D/square_74_P_37_37_50","-20987/1000000"],["HEG2D/square_90_P_45_45_30","-345749/10000000"],["HEG2D/triangular_169_P_169_0_30","-345623/10000000"],["HEG2D/triangular_16_P_16_0_30","-345641/10000000"],["HEG2D/triangular_91_P_91_0_30","-34563/1000000"],["HEG2D/triangular_91_P_91_0_40","-261303/10000000"]]
out=[]
for s in SOURCES:
 j=s['id'];N=s['N'];g=s['lattice'];r=F(str(s['params']['rs']));nu=s['params']['N_up'];nd=s['params']['N_dn']
 assert s['pin']==s['live'] and s['model']=='HEG2D' and s['boundary']=='P'and s['params']['twist']=='Gamma'
 assert j==f'HEG2D/{g}_{N}_P_{nu}_{nd}_{r}'
 kl,kh,cHF=hf(g,N,nu,nd);c=cHF;Uscaled=kh-r*cHF;w=compatible(g,N)
 use=None
 if w is not None:
  U,p,b=opttrial(g,N,r);c=max(c,kl/r-U);Uscaled=min(Uscaled,r*U)
  use=dict(pair=w,U=str(up(U/r)),p=p,b=str(b),HF_win=U/r<kh/r**2-cHF/r)
 direct=c
 for aid,L in ANCHORS:
  if aid.rsplit('_',1)[0]!=j.rsplit('_',1)[0]:continue
  t=F(aid.rsplit('_',1)[1])
  if 0<t<r:c=max(c,(F(L)*t*t-Uscaled)/(r-t))
 a=dict(id=j,N=N,rs=str(r),sha=s['pin'],g=g,HF_upper=str(up(kh/r**2-cHF/r)),cHF=str(cHF),direct=str(direct),c=str(c),trial=use,nominal=s['nominal'],HF_caps=caps(cHF),caps=caps(c))
 out.append(a);print(j,'compat',w,'c',float(c),'neighbor .5',float(F(a['caps'][3]['cap'])),'trial',None if use is None else float(F(use['U'])))
tdl=[]
for r in map(F,(10,20,30,40,50,75,100,150,200)):
 U,p,b=opttrial('triangular',None,r)
 for pol in (0,1):
  k0=F(1,2)if pol==0 else F(1)
  cHF=4*(sq(F(2))[0]if pol==0 else 2)/(3*ph);c=max(cHF,k0/r-U)
  a=dict(rs=str(r),pol=pol,HF_upper=str(up(k0/r**2-cHF/r)),cHF=str(cHF),c=str(c),trial=dict(U=str(up(U/r)),p=p,b=str(b),HF_win=U/r<k0/r**2-cHF/r),HF_caps=caps(cHF),caps=caps(c))
  tdl.append(a);print('TDL',r,pol,float(c),float(F(a['caps'][3]['cap'])))
import gzip,base64
alim=caps(-Mad('triangular'))
assert F(alim[3]['cap'])==F(502726181,50000000000)
z=gzip.compress(json.dumps(dict(finite=out,tdl=tdl,asymptotic=alim),separators=(',',':')).encode(),mtime=0)
print('RESULTGZIP',hashlib.sha256(z).hexdigest(),base64.b64encode(z).decode())
