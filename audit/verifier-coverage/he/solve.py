"""Helium in Hylleraas's coordinates: psi = exp(-k s) sum c s^l t^2m u^n, exact integrals."""
import numpy as np, mpmath as mp
from math import factorial
mp.mp.dps=60; Z=2
def basis(w): return [(l,2*m,n) for l in range(w+1) for m in range(w//2+1) for n in range(w+1) if l+2*m+n<=w]
def I(a,b,c,k): return mp.mpf(1)/((b+1)*(b+c+2))*mp.factorial(a+b+c+2)/(2*k)**(a+b+c+3)
def solve(w,k):
    B=basis(w); k=mp.mpf(k); n=len(B); H=mp.matrix(n); S=mp.matrix(n)
    def d(f):  # polynomials as dict, derivative of poly*exp(-ks) divided by exp
        l,m,q=f; s={}; 
        s={(l,m,q):-k}
        if l: s[(l-1,m,q)]=mp.mpf(l)
        return s,({(l,m-1,q):mp.mpf(m)} if m else {}),({(l,m,q-1):mp.mpf(q)} if q else {})
    D=[d(f) for f in B]
    def integ(p,q,w): 
        t=mp.mpf(0)
        for (a,b,c),x in p.items():
            for (a2,b2,c2),y in q.items():
                for (a3,b3,c3),z in w: t+=x*y*z*I(a+a2+a3,b+b2+b3,c+c2+c3,k)
        return t
    W=[((2,0,1),1),((0,2,1),-1)]
    for i in range(n):
        for j in range(i,n):
            one={B[i]:mp.mpf(1)},{B[j]:mp.mpf(1)}
            S[i,j]=S[j,i]=integ(*one,W)
            t=sum(integ(D[i][q],D[j][q],W) for q in range(3))
            X=[((1,0,2),1),((1,2,0),-1)]; Y=[((2,1,0),1),((0,1,2),-1)]
            t+=integ(D[i][0],D[j][2],X)+integ(D[j][0],D[i][2],X)+integ(D[i][1],D[j][2],Y)+integ(D[j][1],D[i][2],Y)
            t+=integ(*one,[((1,0,1),-4*Z),((2,0,0),1),((0,2,0),-1)])
            H[i,j]=H[j,i]=t
    L=mp.cholesky(S); Li=L**-1; e,v=mp.eigsy(Li*H*Li.T); c=Li.T*v[:,0]
    return e[0],[c[i] for i in range(n)],B
if __name__=="__main__":
    print(solve(0,1.6875)[0])
    for k in (1.75,1.8,1.9,2.0,2.1): print(k,mp.nstr(solve(5,k)[0],14))
