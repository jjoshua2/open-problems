from pathlib import Path
exec(Path('verify.py').read_text().split('out=[]\nfor d,V in MU:')[0])
from collections import Counter
num=0
for d in [1,2]:
 for shape in shapes(d):
  a,b=shape;m=a*b
  # use reversed site order, independent bit annihilation action in Jordan-Wigner basis
  X=list(reversed(list(product(range(a),range(b)))))
  for V in [1,2,4]:
   for scaled in [False,True]:
    E=[]
    for i,(x,y) in enumerate(X):
     for j,(u,v) in enumerate(X):
      if i<j and abs(x-u)+abs(y-v)==1:
       # not accepting an extra wrap in the local open block
       w=F(a,a-1)if x!=u else F(b,b-1)
       E.append((i,j,w if scaled else F(1)))
    origX,origE=local(shape,scaled)
    for n in range(m+1):
     B=[s for s in range(1<<m)if s.bit_count()==n];D={s:i for i,s in enumerate(B)}
     H=S.zeros(len(B))
     for j,s in enumerate(B):
      for u,v,w in E:
       H[j,j]+=S.Rational(V*w)*S.Rational((2*((s>>u)&1)-1)*(2*((s>>v)&1)-1),4)
       for old,new in [(u,v),(v,u)]:
        if (s>>old)&1 and not(s>>new)&1:
         # sign = parity strictly between endpoints, valid both directions
         lo,hi=sorted((old,new));between=(s>>(lo+1))&((1<<(hi-lo-1))-1)
         r=s^(1<<old)^(1<<new);H[D[r],j]-=S.Rational(w)*(-1)**between.bit_count()
     assert H==H.T
     # Map reversed-site state to original ordering including wedge reversal parity: fixed n gives global (-1)^{n(n-1)/2}, cancels.
     rev=lambda s:sum(((s>>i)&1)<<(m-1-i)for i in range(m))
     idx={s:i for i,s in enumerate(B)}
     for j,s0 in enumerate(B):
      s=rev(s0);expected={}
      expected[j]=sum(S.Rational(V*w)*(int((s>>u)&1)-S.Rational(1,2))*(int((s>>v)&1)-S.Rational(1,2))for u,v,w in origE)
      for u,v,w in origE:
       if ((s>>u)^(s>>v))&1:
        old,new=(u,v)if s>>u&1 else(v,u)
        q=pp.hop(s,old,new);i=idx[rev(q[0])];expected[i]=expected.get(i,0)-S.Rational(w)*q[1]
      assert all(H[i,j]==expected.get(i,0)for i in range(len(B)))
     num+=1
print('independent reversed Jordan-Wigner ordering all scaled/unscaled sector matrix equality PASS',num)
# seam pair geometry: pair groups horizontal, actual periodic lattice
for d in [1,2]:
 Lx,Ly=geom(d)
 for a,b in shapes(d):
  assert Lx%(2*a)==0 and Ly%b==0
  # site -> tile and group mapping
  def tile(x,y):return x//a,y//b
  def group(t):return t[0]//2,t[1]
  paired=0;inter=0;within=0
  for x,y in product(range(Lx),range(Ly)):
   for dx,dy in ([(1,0)]if d==1 else [(1,0),(0,1)]):
    u,v=(x+dx)%Lx,(y+dy)%Ly;t1,t2=tile(x,y),tile(u,v)
    if t1==t2:within+=1
    elif group(t1)==group(t2):
     assert dy==0 and x%a==a-1 and u%a==0 and y%b==v%b
     paired+=1
    else:inter+=1
  assert paired+inter+within==d*Lx*Ly
  print(d,a,b,'within',within,'paired',paired,'inter',inter)
