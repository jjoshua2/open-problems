import numpy as np
rng=np.random.default_rng(0)
def two(m,a,b):
    """coefficient of the scalar product of site operators a, b in the hop, - sum (c+P) x c and its conjugate"""
    H=-sum(np.kron(x.T@m.PJ,x)+np.kron(m.PJ@x,x.T) for x in m.AN); X=H.reshape(4,4,4,4).transpose(0,2,1,3).reshape(16,16); y=np.einsum('xy,ax,by->ab',X,m.COMP[a].reshape(2,16),m.COMP[b].reshape(2,16)); g=np.array([[m.cg(1,p,1,q,0,0) for q in m.ms(1)] for p in m.ms(1)]); return float((y*g).sum())*4
def random_left(m,N,mm,wN=3,Jmax=3):
    n=2*m.W; sec=[{(0,0):1}]; A=[]
    for k in range(n):
        d={}
        for l,x in sec[-1].items():
            for r in m.nxt(l):
                if r[1]<=Jmax and abs(r[0]-N*(k+1)/(4*m.W))<=wN and 0<=r[0]<=N: d[r]=d.get(r,0)+x
        sec.append({r:min(x,mm) for r,x in d.items()}); a={}
        for r,x in sec[-1].items():
            ls=[l for l in m.prv(r) if l in sec[-2] and l[1]>=0]; M=np.linalg.qr(rng.normal(size=(sum(sec[-2][l] for l in ls),x)))[0]; c=0
            for l in ls: a[l,r]=M[c:c+sec[-2][l]]; c+=sec[-2][l]
        A.append(a)
    C={r:rng.normal(size=(x,sec[-1][N-r[0],r[1]])) for r,x in sec[-1].items() if (N-r[0],r[1]) in sec[-1]}; A[-1]={q:v for q,v in A[-1].items() if q[1] in C}; return A,C
