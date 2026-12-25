from fractions import Fraction as F
from itertools import product
from collections import Counter
import json
D=((1,0),(0,1),(-1,1),(-1,0),(0,-1),(1,-1))
for Lx,Ly in [(8,6),(12,8),(16,10)]:
 sites=list(product(range(Lx),range(Ly),range(6)));E=set()
 for x,y,i in sites:
  E.add(tuple(sorted(((x,y,i),(x,y,(i+1)%6)))))
 for x,y in product(range(Lx),range(Ly)):
  for k,(dx,dy) in enumerate(D[:3]):
   xx,yy=(x+dx)%Lx,(y+dy)%Ly
   for i,j in product((k,(k+1)%6),((k+3)%6,(k+4)%6)):
    edge=tuple(sorted(((x,y,i),(xx,yy,j))));assert edge not in E;E.add(edge)
 deg=Counter(s for edge in E for s in edge);assert set(deg.values())=={6}and len(deg)==len(sites)
 def tile(s):return s[0]//4,s[1]//2
 internal=sum(tile(a)==tile(b)for a,b in E);nt=Lx*Ly//8
 assert len(E)==144*nt and internal==100*nt and len(E)-internal==44*nt
 print('geometry PASS',Lx,Ly,len(sites),'sites',nt,'tiles, 100 internal 44 crossing per tile')
for rec in json.load(open('qmbl_crossedruby_upper/ring_floors.json')):
 dim=rec['dim'];scale=4 if dim==2 else 1;fac=2 if dim==2 else 1
 states=[t for t in product(range(dim),repeat=6)if sum(t)==3*(dim-1)];index={t:i for i,t in enumerate(states)};q=rec['q'];assert len(states)==len(q)and min(q)>0
 rr=[]
 for i,t in enumerate(states):
  diag=0;off=0
  for k in range(6):
   j=(k+1)%6
   diag+=(2*t[k]-1)*(2*t[j]-1)if dim==2 else(t[k]-1)*(t[j]-1)
   for delta in(-1,1):
    if 0<=t[k]+delta<dim and 0<=t[j]-delta<dim:
     z=list(t);z[k]+=delta;z[j]-=delta;off-=fac*q[index[tuple(z)]]
  rr.append(F(diag*q[i]+off,q[i])/6/scale)
 assert min(rr)==F(rec['ratio_min']) and min(rr)>=F(rec['physical_per_site_floor'])
 u=F('-.477722606')if dim==2 else F('-1.460048959');cross=u-F(rec['physical_per_site_floor']);assert cross<0
 print('floor exact PASS',dim,'ratio',min(rr),'floor',rec['physical_per_site_floor'],'cross',cross)
