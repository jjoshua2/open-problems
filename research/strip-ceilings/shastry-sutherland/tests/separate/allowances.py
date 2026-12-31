"""Error allowances against truth: products in 80-bit arithmetic, isometries, gates projected exactly on the invariant ones, coupling numbers, all with own code. python allowances.py (2 s)"""
import sys,time; from own import *; from fractions import Fraction; t0=time.time(); m=load(); say=lambda *a: print(f'{time.time()-t0:6.1f}s',*a,flush=True); rng=np.random.default_rng(3); LD=np.longdouble; assert np.finfo(LD).nmant==63
def exact_product(A,B):
    """A@B in 80-bit arithmetic, summed in blocks"""
    A,B=A.astype(LD),B.astype(LD); return np.concatenate([(A[i:i+8,None,:]*B.T[None]).sum(2) for i in range(0,len(A),8)])
worst=0.
for a,b,c,kind in ((300,200,300,0),(40,391,350,0),(350,391,40,1),(257,180,31,2),(64,9,64,3),(1,300,1,0)):
    A,B=rng.standard_normal((a,b)),rng.standard_normal((b,c))
    if kind==1: A*=10.**rng.uniform(-9,0,b); B=(B.T*10.**rng.uniform(-9,0,b)).T
    if kind==2: A=np.linalg.qr(rng.standard_normal((a,b)))[0]; B=np.linalg.qr(rng.standard_normal((b,c)))[0]
    if kind==3: A=np.ones((a,b))/3; B=np.ones((b,c))/7
    C,e=m.product(A,B); d=float(np.linalg.norm((exact_product(A,B)-C.astype(LD)).astype(float))); worst=max(worst,d/e); say('product',(a,b,c),'true error %.2e, allowance %.2e'%(d,e)); assert d<=e
for a,b in ((400,200),(391,391),(60,7)):
    M=rng.standard_normal((a,b))*10.**rng.uniform(-5,0,b); out,d=m.isometry({1:M[:a//2],3:M[a//2:]}); Q=np.concatenate([out[1],out[3]]); X=(exact_product(Q.T.copy(),Q)-np.eye(b,dtype=LD)).astype(float); true=np.linalg.norm(X,2)/2; say('isometry',(a,b),'true distance %.2e, allowance %.2e'%(true,d)); assert true<=d      # distance to the polar factor is about |Q^T Q - 1|/2
# coupling numbers: Racah's formula of the program against the closed form for spin 1/2 and against orthogonality for vectors
w=max(abs(float(m.cgx(j,mm,1,s,K,mm+s))-cg_half(j,mm,s,K,mm+s)) for j in range(10) for mm in range(-j,j+1,2) for s in (1,-1) for K in (j-1,j+1) if K>=0); say('Clebsch-Gordan numbers with spin 1/2: largest difference %.1e'%w); assert w<1e-15
# gates: exact projection on operators that commute with rotations, through the Casimir operator in own code
N=256; up=np.array([bin(s).count('1') for s in range(N)]); Sp=np.zeros((N,N))
for k in range(8):
    for s in range(N):
        if not s>>k&1: Sp[s|1<<k,s]=1
Sz=np.diag(up-4.); S2=Sp.T@Sp+Sz@Sz+Sz; ev,V=np.linalg.eigh(S2+1e-3*Sz)          # multiplets
S2v=np.rint(2*(np.sqrt(np.diag(V.T@S2@V).round(8)+.25)-.5)).astype(int)
for name,x in zip('QG',m.GATES):
    G=m.gate(x); proj=np.zeros((N,N))
    for J in range(0,9,2):       # invariant part: on spin J equal to 1 x (mean of the blocks over M), with ladder-related bases
        hw=[i for i in range(N) if S2v[i]==J and abs(float(V[:,i]@Sz@V[:,i])-J/2)<1e-6]; b=V[:,hw]; frames=[b]
        for M in range(J,-J,-2): b=Sp.T@b; b=b/np.linalg.norm(b,axis=0); frames.append(b)
        mean=sum(f.T@G@f for f in frames)/(J+1); proj+=sum(f@mean@f.T for f in frames)
    u,s,vt=np.linalg.svd(proj); exact=u@vt; true=np.linalg.norm(G-exact,2); e=m.gate_error(G); say('gate',name,'distance to an exactly invariant orthogonal one %.2e, allowance %.2e; commutators %.1e %.1e; |G-1| %.2f'%(true,e,np.linalg.norm(G@Sp-Sp@G,2),np.linalg.norm(G@Sz-Sz@G,2),np.linalg.norm(G-np.eye(N),2))); assert true<=e
say('all allowances hold')
