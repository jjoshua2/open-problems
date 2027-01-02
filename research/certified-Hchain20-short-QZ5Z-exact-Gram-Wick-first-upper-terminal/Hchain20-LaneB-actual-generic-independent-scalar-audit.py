
import pathlib,json,math
from fractions import Fraction as F
Q=1<<320;Z=(0,0);ONE=(Q,Q)
def up(a,b):return -(-a//b)
def v(x):x=F(x);return ((x.numerator*Q)//x.denominator,up(x.numerator*Q,x.denominator))
def add(a,b):return a[0]+b[0],a[1]+b[1]
def neg(a):return -a[1],-a[0]
def sc(a,x):
 x=F(x);t=sorted(z*x.numerator for z in a);return t[0]//x.denominator,up(t[1],x.denominator)
def mul(a,b):
 t=[x*y for x in a for y in b];return min(t)//Q,up(max(t),Q)
def inv(a):
 assert a[0]>0;return Q*Q//a[1],up(Q*Q,a[0])
def rt(a):return math.isqrt(a[0]*Q),math.isqrt(a[1]*Q)+int(math.isqrt(a[1]*Q)**2!=a[1]*Q)
def atan(x):
 s=Z
 for j in range(140):s=add(s,v(F((-1)**j,(2*j+1)*x**(2*j+1))))
 return s[0],add(s,v(F(1,281*x**281)))[1]
pi=add(sc(atan(5),16),sc(atan(239),-4))
def expneg(z):
 if z==0:return ONE
 k=0;y=z
 while y>F(1,4):y/=2;k+=1
 t=ONE;s=t
 for j in range(1,161):t=sc(t,y/j);s=add(s,t)
 t=sc(t,y/161);tail=sc(t,2);s=(s[0],s[1]+tail[1])
 s=inv(s)
 for j in range(k): s=mul(s,s)
 return max(0,s[0]),min(Q,s[1])
def boys(z):
 if not z:return ONE
 if z>96:
  b=sc(mul(rt(pi),inv(rt(v(z)))),F(1,2));t=sc(expneg(z),F(1,2)/z);return max(0,b[0]-t[1]),min(Q,b[1])
 t=ONE;s=t
 for k in range(1,769):
  t=sc(t,2*z/(2*k+1));s=add(s,t)
 t=sc(t,2*z/1539);s=(s[0],s[1]+2*t[1]);s=mul(s,expneg(z));return max(0,s[0]),min(Q,s[1])
def encl(raw,a):return F(raw[0])<=F(a[0],Q)<=F(a[1],Q)<=F(raw[1])
def overlap(raw,a):return max(F(raw[0]),F(a[0],Q))<=min(F(raw[1]),F(a[1],Q))
p=pathlib.Path('/tmp/Hchain20-LaneB-actual-20270102/GENERIC-PILOT.json')
for rec in json.loads(p.read_bytes())['records']:
 r=rec['row'];z=r['proof'];a=F(r['alpha']);R=F(r['R'])
 assert encl(z['pi'],pi)
 assert encl(z['J0'],sc(rt(mul(v(a),inv(pi))),2))
 assert encl(z['attraction_prefactor'],sc(rt(mul(v(2*a),inv(pi))),2))
 for d,raw in z['overlap_table']: assert encl(raw,expneg(a*R*R*d*d/2)),('exp',d)
 for key,den in [('boys_attraction',2),('boys_eri',4)]:
  for d,raw in z[key]:
   b=boys(a*R*R*d*d/den)
   assert encl(raw,b), (key,d,raw,[str(F(x,Q))for x in b])
 print('pilot',rec['index'],'all independent 320-bit scalar enclosures contained (32 exp +126 Boys+pi/prefactors)')
