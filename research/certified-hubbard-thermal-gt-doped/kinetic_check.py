# Independent direct mixed-cell Legendre check of inherited exact free kinetic lower.
from intervals import *
from bisect import bisect_left,bisect_right
import json
M=4096
C=[cos(PI*F(i,M))for i in range(M+1)]
A=[-2*cos(PI*F(2*i+1,2*M)).u for i in range(M)]
cl=[-2*v.u for v in C[:-1]];ch=[-2*v.l for v in C[1:]]
check(A==sorted(A)and cl==sorted(cl)and ch==sorted(ch))
pref=[0]
for v in A:pref.append(pref[-1]+v)
for r in json.load(open('prior_kinetic_floors.json')):
 n=F(r['n'])
 if n not in (F(3,10),F(3,5),F(7,8)):continue
 mu=F(r['mu']);m=mu*D;z=F(0);cross=0
 for i,a in enumerate(A):
  j=bisect_left(A,m-a);z+=j*(a-m)+pref[j]
  inside=bisect_right(ch,m-ch[i]);outside=M-bisect_left(cl,m-cl[i])
  check(inside+outside<=M);cross+=M-inside-outside
 h=PI.upper()/M;err=2*(h*h/6+2*h*F(cross,M*M))
 lower=mu*n+2*z/(M*M*D)-err
 check(lower>=F(r['lower']))
 print(n,mu,'mixed',cross,'checked lower',float(lower),'inherited',r['lower'],flush=True)
print('PASS all three prior density kinetic anchors')
