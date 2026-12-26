import sys,json
W=json.load(open(sys.argv[1])); W=W[1] if isinstance(W,list) else W
expected=json.load(open(sys.argv[2]))
import numpy as np,json,math
from itertools import combinations
from fractions import Fraction as F

def parity(a):
    x=a.copy()
    for k in [16,8,4,2,1]:x^=x>>k
    return (1-2*(x&1).astype(np.int64))
def car(a,ops):
    x=a.copy();sg=np.ones(len(a),np.int64)
    for i,c in ops:
      b=np.uint64(1<<i)
      assert np.all(((x&b)!=0)!=bool(c))
      sg*=parity(x&(b-1));x^=b
    return x,sg
def masks(N,n):return [sum(1<<i for i in x)for x in combinations(range(N),n)]
def full_sector(n):
    s=[]
    for D in combinations(range(16),n):
      d=sum(1<<i for i in D)
      for U in combinations([i for i in range(16)if not(d>>i&1)],n):
        s.append(sum(1<<i for i in U)|(d<<16))
    a=np.array(sorted(s),np.uint64);assert len(a)==math.comb(16,n)*math.comb(16-n,n) and np.all(a[1:]>a[:-1])
    return a
def local(h):
    n=(8-h)//2;states=[]
    for U in combinations(range(8),n):
      for D in combinations([i for i in range(8)if i not in U],n):states.append(sum(1<<(2*i)for i in U)|sum(1<<(2*i+1)for i in D))
    q=np.array(W["tiles"][str(h)]["q"],np.int64);assert len(q)==len(states)
    return np.array(states,np.uint64),q
def seed(a,b,sector):
    x,u=local(a);y,v=local(b);m=(x[:,None]|(y[None,:]<<16)).ravel();q=(u[:,None]*v[None,:]).ravel()
    U=np.zeros(len(m),np.uint64);D=U.copy()
    for i in range(16):
      U|=((m>>(2*i))&1)<<i;D|=((m>>(2*i+1))&1)<<i
    sg=np.ones(len(m),np.int64)
    for i in range(16):
      t=((D>>i)&1)!=0;sg[t]*=parity(U[t]>>(i+1))
    k=np.searchsorted(sector,U|(D<<16));assert np.all(sector[k]==(U|(D<<16))) and len(set(k))==len(k)
    out=np.zeros(len(sector),np.int64);out[k]=sg*q
    return out
def transitions(s,i,j,hop,ex):
    ui=(s>>i)&1;di=(s>>(16+i))&1;uj=(s>>j)&1;dj=(s>>(16+j))&1
    if ex:
      for m,ops in [((ui&dj)!=0,[(i,False),(16+i,True),(16+j,False),(j,True)]),((di&uj)!=0,[(16+i,False),(i,True),(j,False),(16+j,True)])]:
        idx=np.flatnonzero(m)
        if len(idx):
          yield idx,idx,np.full(len(idx),-1,np.int64)
          x,sg=car(s[idx],ops);dst=np.searchsorted(s,x);assert np.all(s[dst]==x);yield idx,dst,sg
    if hop:
      for a,b in [(i,j),(j,i)]:
        for sp in (0,16):
          m=(((s>>a)&1)==0)&(((s>>(a+16))&1)==0)&(((s>>(b+sp))&1)!=0);idx=np.flatnonzero(m)
          if len(idx):
            x,sg=car(s[idx],[(b+sp,False),(a+sp,True)]);dst=np.searchsorted(s,x);assert np.all(s[dst]==x);yield idx,dst,-10*sg
def apply(s,V,E,hop=True,ex=True,p=999983):
    assert p*20*len(E)<2**62
    out=np.zeros_like(V)
    for i,j in E:
      for src,dst,w in transitions(s,i,j,hop,ex):
        # source map is injective on distinct states by literal CAR, destinations unique within term
        out[...,dst]+=V[...,src]*w
    return out%p
def primes(n):
    r=[];p=999983
    while len(r)<n:
      if all(p%j for j in range(2,math.isqrt(p)+1)):r.append(p)
      p-=2
    return r
def verify(a,b,expect):
    n=(16-a-b)//2;s=full_sector(n);assert np.all((s&(s>>16)&65535)==0) and np.all(np.bitwise_count(s&65535)==n) and np.all(np.bitwise_count(s>>16)==n)
    # independent coordinate->bond map
    points=[(x+4*t,y)for t in range(2)for y in range(2)for x in range(4)];idx={p:i for i,p in enumerate(points)}
    Eset={tuple(sorted((idx[(x,y)],idx[((x+1)%8,y)])))for x,y in points}|{tuple(sorted((idx[(x,0)],idx[(x,1)])))for x in range(8)}
    E=sorted(Eset);K=[p for p in E if p[0]//8!=p[1]//8];H0=[p for p in E if p not in K]
    assert E==list(map(tuple,expect["E"])) and K==list(map(tuple,expect["K"])) and len(E)==24 and len(K)==4
    v=seed(a,b,s)
    G=np.array(expect["G"],dtype=object);G=np.vectorize(int,otypes=[object])(G);H=np.vectorize(int,otypes=[object])(np.array(expect["H"],dtype=object));D=np.vectorize(int,otypes=[object])(np.array(expect["D"],dtype=object))
    ma=int(np.max(np.abs(v)))*40*200;mb=ma*240
    bound=max(len(s)*ma*ma,len(s)*ma*mb)
    assert max(abs(int(z))for z in np.r_[G.ravel(),H.ravel(),D.ravel()])<=bound
    P=primes(8);mod=math.prod(P);assert mod>2*bound and len(set(P))==len(P)
    for p in P:
      assert len(s)*(p-1)**2<2**62
      kh=apply(s,v%p,K,True,False,p);ke=apply(s,v%p,K,False,True,p);z=(kh+ke)%p
      R=np.array([v%p,kh,ke,apply(s,z,K,p=p),apply(s,z,H0,p=p)]);HR=apply(s,R,E,p=p)
      assert np.array_equal((R@R.T)%p,np.array(G%p,np.int64))
      assert np.array_equal((R@HR.T)%p,np.array(H%p,np.int64))
      for i in range(16):
        u=((s>>i)&1)!=0;d=((s>>(i+16))&1)!=0
        Ru=R[:,u];Rd=R[:,d]
        uG=(Ru@Ru.T)%p;dG=(Rd@Rd.T)%p
        assert np.array_equal(uG,dG)
        assert np.array_equal((uG+dG)%p,np.array(D[i]%p,np.int64))
      print("prime",a,b,p,"PASS",flush=True)
    assert all(sum(int(D[i][j,k])for i in range(16))==(16-a-b)*int(G[j,k])for j in range(5)for k in range(5))
    print("all Gram,H,density and spin zero exact",a,b,"bound",bound,"mod",mod,flush=True)
for a,b,m in [(2,2,expected[0]),(2,0,expected[1])]:verify(a,b,m)
