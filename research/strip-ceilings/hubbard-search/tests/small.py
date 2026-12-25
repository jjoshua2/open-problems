"""W = 2: search and proof code against exact diagonalisation of the 4 x 2 strip"""
from common import *; import numpy as np, math
from ed import ground
m=load(); m.W=2; W=2; rng=np.random.default_rng(0)
AN,PJ,COMP=m.AN,m.PJ,m.COMP
def two(a,b):
    """coefficient of the scalar product of site operators a, b in the hop, - sum (c+P) x c and its conjugate"""
    H=-sum(np.kron(x.T@PJ,x)+np.kron(PJ@x,x.T) for x in AN); X=H.reshape(4,4,4,4).transpose(0,2,1,3).reshape(16,16); y=np.einsum('xy,ax,by->ab',X,COMP[a].reshape(2,16),COMP[b].reshape(2,16)); g=np.array([[m.cg(1,p,1,q,0,0) for q in m.ms(1)] for p in m.ms(1)]); return float((y*g).sum())*4
def bare():
    out={((i,2,0),):8. for i in range(W)}
    for i,j in [(0,1)]+[(x,W+x) for x in range(W)]:
        for a,b in ((4,6),(4,7),(5,6),(5,7),(6,4),(6,5),(7,4),(7,5)): out[(i,a,1),(j,b,0)]=two(a,b)
    return out
def grid():
    h={}
    for y in range(4):
        for x in range(W):
            for a,b in ((x+1,y),(x,y+1)):
                if b<4 and a<W: h[y*W+x,b*W+a]=-1.
    return h
def random_left(N,mm,wN=3,Jmax=3):
    n=2*W; sec=[{(0,0):1}]; A=[]
    for k in range(n):
        d={}
        for l,x in sec[-1].items():
            for r in m.nxt(l):
                if r[1]<=Jmax and abs(r[0]-N*(k+1)/(4*W))<=wN and 0<=r[0]<=N: d[r]=d.get(r,0)+x
        sec.append({r:min(x,mm) for r,x in d.items()}); a={}
        for r,x in sec[-1].items():
            ls=[l for l in m.prv(r) if l in sec[-2] and l[1]>=0]; M=np.linalg.qr(rng.normal(size=(sum(sec[-2][l] for l in ls),x)))[0]; c=0
            for l in ls: a[l,r]=M[c:c+sec[-2][l]]; c+=sec[-2][l]
        A.append(a)
    C={r:rng.normal(size=(x,sec[-1][N-r[0],r[1]])) for r,x in sec[-1].items() if (N-r[0],r[1]) in sec[-1]}; A[-1]={q:v for q,v in A[-1].items() if q[1] in C}; return A,C
def fermions(n): 
    out=[]
    for i in range(n): out.append([m.on(n,i,AN[z],before=PJ) for z in (0,1)])
    return out
for N in (6,8,4):
    e=ground(8,grid(),8.,N//2,N//2); s=m.Half(m.strip_hamiltonian(bare(),1e-9),N); s.start(*random_left(N,200)); s.middle(40)
    for i in range(6): x=s.cycle(200,20,4)
    P=m.Proof(s.A,s.C,N,lambda *a: None); er,xr=P.rows(); v=P.vertical(); f=fermions(3); tot=er
    for c in (0,1): R,_=m.density(v[0,1,W+c],3); R=R+R.T; tot+=2*float((R*-sum(f[c][z].T@f[2][z]+f[2][z].T@f[c][z] for z in (0,1))).sum())
    X=P.step(False,0,P.ident(0),m.ALL); Y=P.step(True,1,P.R[2],m.ALL); R2,_=m.density(P.join(X,Y),2); f=fermions(2); H=-sum(f[0][z].T@f[1][z]+f[1][z].T@f[0][z] for z in (0,1))+8*sum(y[0].T@y[0]@y[1].T@y[1] for y in f); tot+=2*float((R2*H).sum())
    print('N',N,'exact %.8f'%e,'search %.6f %.6f'%x,'proof code %.8f'%tot,'trace of a density %.12f'%np.trace(R2),'error of rows %.0e'%xr,flush=True)
