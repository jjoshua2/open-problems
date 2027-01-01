"""Exact normalized Rayleigh energy of a tiled open block, in units t per site."""
import math,sys,json,hashlib
import numpy as np
path=sys.argv[1]
src=open(path,'rb').read()
x=json.loads(src)
q=np.array(x['q']);a=np.array(x['a'],dtype=object)
n,m,d,D=a.shape
assert d==D==len(q) and n==2 and np.all(a==a.transpose(0,1,3,2))
for s,j,l,r in zip(*np.nonzero(a)):
    assert q[l]+q[r]==s
assert all(type(v) is int for v in a.flat)
print(path,hashlib.sha256(src).hexdigest())
def op(s,t,j,k):
    return math.factorial(max(j,k))*np.kron(a[s,j],a[t,k])
E=0;F=0;B=0
for j in range(m):
    B=B+op(0,1,j,j)
    for s in (0,1):
        v=op(s,s,j,j);E=E+v; F=F+(16*j-9)*v
        if j:F=F+(24*s-12)*(op(s,s,j,j-1)+op(s,s,j-1,j))
H=-16*(B@B+B.T@B.T)
active=np.where((q[:,None]==q).ravel())[0]
for M in (E,F,H):
    assert not np.any(M[np.ix_(np.setdiff1d(np.arange(d*d),active),active)])
E,F,H=[v[np.ix_(active,active)] for v in (E,F,H)]
k=list(active).index(list(q).index(0)*(d+1))
v=np.eye(len(active),dtype=object)[k];w=v*0;b=w.copy()
for L in range(1,1025):
    v,w,b=E@v,E@w+F@v+H@b,v
    if L in (2,4,8,16,32,64,128,256,512,1024):
        assert v[k]>0
        p=w[k];den=16*L*v[k]
        print(L,'ticks 1e-12',p*10**12//den,-((-p*10**12)//den),'target',p*1000000< -1397336*den, flush=True)
