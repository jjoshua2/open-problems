# kinetic balance with the heavy tail of the gradient form handled: python3 tail.py KEEPDIR...
# Near a node |grad log psi|^2 ~ 1/d^2 with weight d^2, so P(> x) = A x^(-3/2): infinite variance, and a finite sample usually falls short.
import sys,glob,numpy as np
A=[];B=[]
for D in sys.argv[1:]:
    Z=[np.load(q) for q in sorted(glob.glob(D+'/r*.npz'))]; K=np.concatenate([z['K'] for z in Z],1); A.append(K[0]); B.append(K[1])
a=np.concatenate([x.ravel() for x in A]); b=np.concatenate([x.ravel() for x in B]); n=len(a); W=np.tile(np.arange(A[0].shape[1]),n//A[0].shape[1])
s=np.sort(b)[::-1]
print('plain difference %.1f +- %.1f'%((a-b).mean(),(a-b).std()/n**.5),'largest samples',s[:4].round(0),'median',np.median(b).round(0))
def est(b,q):
    xc=np.quantile(b,1-q); base=np.median(b); y=b-base; yc=xc-base; m=(y>yc); return b[~m].sum()/len(b)+(base+3*yc)*m.mean(),1/np.mean(np.log(y[m]/yc))
r=np.random.default_rng(1)
for q in (.03,.01,.003):
    m,h=est(b,q); bs=[]
    for _ in range(40): i=r.integers(0,n,n); bs.append(a[i].mean()-est(b[i],q)[0])
    print(f'tail from the top {q}: exponent {h:.2f} (1.5 expected), difference with the tail summed exactly {a.mean()-m:+.1f} +- {np.std(bs):.1f}')
