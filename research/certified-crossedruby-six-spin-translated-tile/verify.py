"""Exact rational variational upper for crossed-ruby spin 1/2 and 1, tiled six-site blocks. No optimizer or floating acceptance."""
from fractions import Fraction as F
from itertools import product
from collections import Counter
from math import ceil
W=[{"dim":2,"base":[[0,-1,1],[0,0,0],[0,0,5],[1,-1,2],[1,-1,3],[1,0,4]],"bonds":[[0,2],[0,4],[1,2],[1,3],[1,4],[1,5],[2,3],[2,4],[3,4],[3,5]],"parity":-1,"q":[-40627413393510,138710665812261,-40627413393510,-57455839025240,-40627413393510,23798987761780,57455839025240,-40627413393510,-57455839025241,57455839025240,-57455839025240,57455839025241,40627413393510,-57455839025240,-23798987761780,40627413393510,57455839025240,40627413393510,-138710665812261,40627413393510],"norm":"79228162514264023324946923604","num":"-923551142883871481527888474744","raw":"-115443892860483935190986059343/237684487542792069974840770812","upper":"-24285113/50000000"},{"dim":3,"base":[[0,-1,1],[0,0,0],[0,0,5],[1,-1,2],[1,-1,3],[1,0,4]],"bonds":[[0,2],[0,4],[1,2],[1,3],[1,4],[1,5],[2,3],[2,4],[3,4],[3,5]],"parity":1,"q":[-5357784615252,31599762329854,-10715569230504,-15526408484098,-104967910858407,31599762329854,41768386198700,-5357784615252,-15526408484098,-10715569230504,-10715569230504,5904729976909,10168623868846,31599762329854,-21431138461007,-31052816968196,5904729976909,20337247737693,16073353845755,31599762329854,41768386198700,-10715569230504,-31052816968196,-21431138461007,10168623868846,16073353845755,-5357784615252,5904729976909,10168623868846,-2187781446629,-9621678507189,-10715569230504,-10715569230504,-15526408484098,5904729976909,20337247737693,16073353845755,-9621678507189,-21431138461007,-5357784615252,-15526408484098,-10715569230504,10168623868846,16073353845755,-10715569230504,-15526408484098,10168623868846,10715569230504,41768386198700,-31052816968196,-26788923076259,10168623868846,21431138461007,10168623868846,41768386198700,21431138461007,-15526408484098,-26788923076259,-9621678507189,10715569230504,10168623868846,-15526408484098,20337247737693,21431138461007,-9621678507189,-26788923076259,-15526408484098,-31052816968196,-26788923076259,20337247737693,42862276922015,20337247737693,-26788923076259,-31052816968196,-15526408484098,-26788923076259,-9621678507189,21431138461007,20337247737693,-15526408484098,10168623868846,10715569230504,-9621678507189,-26788923076259,-15526408484098,21431138461007,41768386198700,10168623868846,21431138461007,10168623868846,-26788923076259,-31052816968196,41768386198700,10715569230504,10168623868846,-15526408484098,-10715569230504,16073353845755,10168623868846,-10715569230504,-15526408484098,-5357784615252,-21431138461007,-9621678507189,16073353845755,20337247737693,5904729976909,-15526408484098,-10715569230504,-10715569230504,-9621678507189,-2187781446629,10168623868846,5904729976909,-5357784615252,16073353845755,10168623868846,-21431138461007,-31052816968196,-10715569230504,41768386198700,31599762329854,16073353845755,20337247737693,5904729976909,-31052816968196,-21431138461007,31599762329854,10168623868846,5904729976909,-10715569230504,-10715569230504,-15526408484098,-5357784615252,41768386198700,31599762329854,-104967910858407,-15526408484098,-10715569230504,31599762329854,-5357784615252],"norm":"79228162514263795158952297577","num":"-696877569377104621259795314596","raw":"-116146261562850770209965885766/79228162514263795158952297577","upper":"-18324649/12500000"}]
D=((1,0),(0,1),(-1,1),(-1,0),(0,-1),(1,-1))
def neigh(v):
 x,y,i=v;A={(x,y,(i-1)%6),(x,y,(i+1)%6)}
 for k in (i,(i-1)%6):
  dx,dy=D[k];A.update((x+dx,y+dy,(k+j)%6)for j in(3,4))
 assert len(A)==6
 return A
base=tuple(map(tuple,W[0]['base']));assert tuple(map(tuple,W[1]['base']))==base and sorted(i for x,y,i in base)==list(range(6))
# Each site (x,y,i) belongs to unique translated tile anchored at (x-u_i,y-v_i);
# since base has exactly one of each local label i, translates by every Z² anchor partition sites.
offs={i:(x,y)for x,y,i in base}
E=[(i,j)for i,a in enumerate(base)for j,b in enumerate(base)if i<j and b in neigh(a)]
assert len(E)==10 and all(a in neigh(b)for a in base for b in neigh(a))
assert [list(x)for x in E]==W[0]['bonds']==W[1]['bonds']
for Lx,Ly in [(4,4),(8,6),(12,8)]:
 # Independent periodic torus lift, anchor assignment, unique edge count and equal degree.
 sites=list(product(range(Lx),range(Ly),range(6)));blocks={}
 for x,y,i in sites:
  u,v=offs[i];blocks[x,y,i]=((x-u)%Lx,(y-v)%Ly)
 cnt=Counter(blocks.values());assert len(cnt)==Lx*Ly and set(cnt.values())=={6}
 edges=set()
 for x,y,i in sites:
  for a,b,j in neigh((x,y,i)):edges.add(tuple(sorted(((x,y,i),(a%Lx,b%Ly,j)))))
 deg=Counter(z for pair in edges for z in pair);assert len(deg)==len(sites)and set(deg.values())=={6}
 inner=Counter(blocks[x]for x,y in edges if blocks[x]==blocks[y]);assert set(inner.values())=={10}and len(inner)==Lx*Ly
 assert len(edges)==18*Lx*Ly and sum(inner.values())==10*Lx*Ly
 print('exact periodic disjoint tiling',Lx,Ly,'10 internal,8 crossing allocated per translated tile')
for w in W:
 dim=w['dim'];q=w['q'];parity=w['parity'];states=[t for t in product(range(dim),repeat=6)if sum(t)==3*(dim-1)];idx={s:i for i,s in enumerate(states)}
 assert len(q)==len(states) and parity in(-1,1) and all(type(x)==int for x in q)
 assert all(q[idx[tuple(dim-1-a for a in s)]]==parity*q[i]for i,s in enumerate(states))
 # fixed m0 and spin inversion eigenstate imply all one-spin expectations vanish, explicitly verify Sz expectation too
 assert all(sum(q[i]**2*(2*t[k]-(dim-1))for i,t in enumerate(states))==0 for k in range(6))
 norm=sum(a*a for a in q);assert norm>0 and norm==int(w['norm'])
 num=0
 for i,t in enumerate(states):
  for a,b in E:
   num+=q[i]**2*((2*t[a]-1)*(2*t[b]-1)if dim==2 else (t[a]-1)*(t[b]-1))
   for s in(-1,1):
    if 0<=t[a]+s<dim and 0<=t[b]-s<dim:
     z=list(t);z[a]+=s;z[b]-=s;num+=(2 if dim==2 else 1)*q[i]*q[idx[tuple(z)]]
 assert num==int(w['num'])
 e=F(num,norm*6*(4 if dim==2 else 1));u=F(ceil(e*10**9),10**9);assert e==F(w['raw'])and u==F(w['upper'])
 old=F('-.477722606' if dim==2 else '-1.460048959');L=F('-.541'if dim==2 else '-1.62');nom=F('-.48946'if dim==2 else '-1.49');ring=F('-.467129273'if dim==2 else '-1.436237197')
 assert L<u<old and nom<u
 print('EXACT',dim,'norm',norm,'num',num,'Rayleigh',str(e),'physical upper',str(u),'QMBL raw upper',str(4*u),'strict gain',str(old-u),'interring per site <=',str(u-ring))
