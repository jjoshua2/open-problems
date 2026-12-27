import numpy as np, pair
# brute: compute ratio from definition of M blocks using f and inverse
L=M=2; N=12; n=6
c=pair.dirac(L,M,1,-1)
f=c.f
x=np.array([-1,-1,1,1,1,1,-1,-1,1,-1,1,-1])
up=np.nonzero(x>0)[0]; dn=np.nonzero(x<0)[0]
D=f[np.ix_(up,dn)]
B=np.linalg.inv(D)
# slots
slot=np.empty(N,int); slot[up]=np.arange(n); slot[dn]=np.arange(n)
def Mblk(qsite, psite):
    q=slot[qsite]; p=slot[psite]
    # X(q,a) a over up slots: f(dn_q, dn_k) * B(k,a)
    X=f[qsite, dn] @ B
    # Z
    Z=f[qsite, up] - X @ f[np.ix_(up,up)]
    Y=B @ f[dn, up]  #? 
    # from code: y = bs[k]*g with g = f[up[k], up[c]], bs = B row s
    Yrow = B[q] @ f[np.ix_(up, up)]
    return X, Z, Yrow
# check one exchange
o,r,e=c.probe(x[None].astype(np.int32), pair.HOST)
def amp(x):
    up=np.nonzero(x>0)[0]; dn=np.nonzero(x<0)[0]
    return np.linalg.det(f[np.ix_(up,dn)])
for bb,(i,j) in enumerate(zip(c.bi,c.bj)):
    i,j=int(i),int(j)
    if x[i]==x[j]: continue
    p,q = (i,j) if x[i]>0 else (j,i)
    qi=slot[q]; pi=slot[p]
    X = f[q, dn] @ B
    Z = f[q, up] - (f[q, dn] @ B) @ f[np.ix_(up, up)]
    Y = B[qi] @ f[np.ix_(up, up)]
    # M block: [X(q,p), Z(q,p); -B(q,p), Y(q,p)]
    m00=X[pi]; m01=Z[pi]; m10=-B[qi, pi]; m11=Y[pi]
    det=m00*m11-m01*m10
    y=x.copy(); y[i],y[j]=y[j],y[i]
    print(i,j,'cpp',r[0,bb,0],' -det',-det,' amp',amp(y)/amp(x))
