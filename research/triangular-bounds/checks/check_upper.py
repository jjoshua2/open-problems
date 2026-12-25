"""Independent check of the upper end of run.py, by brute force.

    python check_upper.py RUN.PY [bond dimension] [seed]

Takes a random strip state of small bond dimension and random gates f, G, and computes the energy per site of the whole
state from its definition: a plain list of the bonds of the triangular lattice, spins S = sigma/2 in the laboratory frame,
120-degree rotations of every site, and dense density matrices of up to ten spins per strip.  No operator words, no edge
matrices and no error bounds are used, and nothing is imported from run.py except the functions that are being checked."""
import sys,math,importlib.util
import numpy as np
I2=np.eye(2); SX=np.array([[0,1],[1,0]])/2; SZ=np.array([[1,0],[0,-1]])/2; JY=np.array([[0,1],[-1,0]])/2          # JY = i S^y is real: S^y S^y = - JY JY

class StripState:
    """uniform matrix-product state; sites (x,y) are ordered column by column, y = 0..W-1"""
    def __init__(s,A):
        s.A=A; s.W=len(A); D=A[0].shape[1]; T=np.eye(D*D)
        for a in A: T=T@np.einsum('sab,scd->acbd',a,a).reshape(D*D,D*D)
        w,v=np.linalg.eig(T); k=np.argmin(abs(w-1)); r=v[:,k].real.reshape(D,D); s.rho=r/np.trace(r)
    def density(s,sites,ins={}):
        """density matrix (ket, bra) of `sites` in the order given; ins: operators applied to other sites"""
        cols=[x for x,_ in list(sites)+list(ins)]; order=[(x,y) for x in range(min(cols),max(cols)+1) for y in range(s.W)]; D=len(s.rho); L=np.eye(D)[None]; met=[]
        for p in order:
            a=s.A[p[1]]
            if p in sites: L=np.einsum('nab,sac,tbd->nstcd',L,a,a,optimize=True).reshape(-1,D,D); met.append(p)      # s: ket, t: bra
            else: o=ins.get(p,I2); L=np.einsum('nab,sac,ts,tbd->ncd',L,a,o,a,optimize=True)
        M=np.einsum('nab,ab->n',L,s.rho).reshape([2,2]*len(met)); n=len(met); pos=[met.index(p) for p in sites]
        return M.transpose([2*i for i in pos]+[2*i+1 for i in pos]).reshape(2**n,2**n)

def permuted(M,old,new):
    n=len(old); q=[old.index(k) for k in new]; return M.reshape([2]*(2*n)).transpose(q+[n+i for i in q]).reshape(2**n,2**n)
def traced(M,n,first):          # trace over the first `first` of n spins
    a=2**first; b=2**(n-first); return np.einsum('iaib->ab',M.reshape(a,b,a,b))
def turn(M,u,before):          # (1 x u x 1) M (1 x u x 1)^T, with `before` spins in front of the ones that u acts on
    n=len(M); g=len(u); a=2**before
    for _ in (0,1): M=np.einsum('ij,ajr->air',u,M.reshape(a,g,-1),optimize=True).reshape(n,n).T
    return M
def one(o,k,n): return np.kron(np.kron(np.eye(2**k),o),np.eye(2**(n-k-1)))

class Circuit:
    """rows of the lattice: lower strip y = 0..W-1, upper strip y = W..2W-1.  f acts on (B,T) of columns 2k, 2k+1, then G on (b,B,T,t) of columns 2k+1, 2k+2,
    where b,B are the rows W-2,W-1 and T,t the rows W,W+1"""
    def __init__(s,strip,f,G): s.p=strip; s.W=strip.W; s.f=f; s.G=G; s.touched=range(s.W-2,s.W+2); s.memo={}
    def lower(s,sites): return [(x,y) for x,y in sites if y<s.W]
    def upper(s,sites): return [(x,y) for x,y in sites if y>=s.W]
    def strips(s,sites,ins):         # density of the two strips before the circuit
        lo,up=s.lower(sites),s.upper(sites); a=s.p.density(lo,{k:o for k,o in ins.items() if k[1]<s.W}); b=s.p.density([(x,y-s.W) for x,y in up],{(x,y-s.W):o for (x,y),o in ins.items() if y>=s.W}); return lo,up,a,b
    def eight(s,key,ins):
        """density of (b,B,T,t) of columns 1, 2 after the circuit, with operators on untouched sites"""
        if key in s.memo: return s.memo[key]
        W=s.W; b,B,T,t=s.touched; c=lambda x:[(x,B),(x,T)]; rest=[(1,b),(1,t),(2,b),(2,t)]; order=c(0)+c(1)+c(2)+c(3)+rest
        lo,up,a,q=s.strips(order,ins); M=turn(turn(permuted(np.kron(a,q),lo+up,order),s.f,0),s.f,4)
        eight=[(x,y) for x in (1,2) for y in (b,B,T,t)]; M=traced(permuted(M,order,c(0)+c(3)+eight),12,4); M=s.G@M@s.G.T; s.memo[key]=M; return M
    def across(s,o2,o3):
        """sum over k of <o2[k] o3[k]>: operators on (b,B,T,t) of column 2 and of column 3"""
        W=s.W; b,B,T,t=s.touched; left=[(0,B),(0,T),(1,b),(1,B),(1,T),(1,t),(2,b),(2,t),(2,B),(2,T)]; right=[(3,B),(3,T),(3,b),(3,t),(4,b),(4,t),(4,B),(4,T),(5,B),(5,T)]
        if 'halves' not in s.memo:
            lo,up,a,q=s.strips(left+right,{}); H=[]
            for M in (a,q): U,d,V=np.linalg.svd(M.reshape(32,32,32,32).transpose(0,2,1,3).reshape(1024,1024)); n=int((d>1e-14).sum()); H.append(((U[:,:n]*d[:n]).T.reshape(n,32,32),V[:n].reshape(n,32,32)))      # density = sum_k (left part) x (right part)
            s.memo['halves']=H
        H=s.memo['halves']; gl=[(0,B),(0,T)]+[(x,y) for x in (1,2) for y in (b,B,T,t)]; gr=[(5,B),(5,T)]+[(x,y) for x in (3,4) for y in (b,B,T,t)]; tot=0
        lf=[(0,B),(0,T),(1,B),(1,T)]+[p for p in left if p[0]==1 and p[1] in (b,t)]+left[6:]; rf=[(4,B),(4,T),(5,B),(5,T)]+[p for p in right if p[0]==3 or p[1] in (b,t)]; L=[]; R=[]
        for k in range(len(o2)):      # Heisenberg picture of each half: through G, then through f of columns 0,1 (4,5)
            m=permuted(turn(np.kron(np.eye(64),o2[k]),s.G.T,2),gl,left); L.append(permuted(turn(permuted(m,left,lf),s.f.T,0),lf,left))
            m=permuted(turn(np.kron(np.eye(4),np.kron(o3[k],np.eye(16))),s.G.T,2),gr,rf); R.append(permuted(turn(m,s.f.T,0),rf,right))
        f=s.f.reshape(4,4,4,4)          # out2,out3,in2,in3 with index (B,T) of a column
        for i in range(len(H[0][0])):
            for j in range(len(H[1][0])):
                x=permuted(np.kron(H[0][0][i],H[1][0][j]),s.lower(left)+s.upper(left),left).reshape(256,4,256,4); y=permuted(np.kron(H[0][1][i],H[1][1][j]),s.lower(right)+s.upper(right),right).reshape(4,256,4,256)
                for k in range(len(o2)):       # tr f (x y) f' (l r): x[p a;q b] with l[q c;p d] on columns up to 2, y[e p;g q] with r[h q;m p] on the others
                    X=np.einsum('paqb,qcpd->abcd',x,L[k].reshape(256,4,256,4),optimize=True); Y=np.einsum('epgq,hqmp->eghm',y,R[k].reshape(4,256,4,256),optimize=True)
                    tot+=np.einsum('abcd,eghm,dmae,chbg->',X,Y,f,f,optimize=True)
        return tot
    def energy(s):
        """energy per site: all bonds that start in the two columns 1, 2 and the W rows 2 .. W+1"""
        W=s.W; E=0; todo=[]; phase=lambda p: 2*math.pi/3*(p[0]-p[1]); count=0
        def turned(p,a):           # laboratory spin component a of site p in terms of the spins of the rotating frame, S^y as i JY
            c,z=math.cos(phase(p)),math.sin(phase(p)); return {0:c*SX-z*SZ,1:z*SX+c*SZ,2:JY}[a]
        for x in (1,2):
            for y in range(2,W+2):
                for p,q in (((x,y),(x+1,y)),((x,y),(x,y+1)),((x,y+1),(x+1,y))):
                    count+=1
                    for a in range(3):
                        sg=-1 if a==2 else 1; o={p:turned(p,a),q:turned(q,a)}; hit=[k for k in (p,q) if k[1] in s.touched]
                        if not hit:
                            assert (p[1]<W)==(q[1]<W); sh=0 if p[1]<W else W; E+=sg*np.einsum('ii->',s.p.density([],{(k[0],k[1]-sh):v for k,v in o.items()}).reshape(1,1)); continue
                        cols={k[0] for k in hit}
                        if cols=={2,3}: todo.append((sg*one(o[p],p[1]-W+2,4),one(o[q],q[1]-W+2,4))); continue
                        if cols=={3}: o={(k[0]-2,k[1]):v for k,v in o.items()}         # the state repeats every two columns
                        M=np.eye(256); ins={}
                        for k,v in o.items():
                            if k[1] in s.touched: M=M@one(v,4*(k[0]-1)+k[1]-W+2,8)
                            else: ins[k]=v
                        E+=sg*np.trace(s.eight(tuple(sorted((k,v.tobytes()) for k,v in ins.items())),ins)@M)
        assert count==6*W; return (E+s.across([a for a,_ in todo],[b for _,b in todo]))/2/W

if __name__=='__main__':
    path=sys.argv[1]; D=int(sys.argv[2]) if len(sys.argv)>2 else 2; rng=np.random.default_rng(int(sys.argv[3]) if len(sys.argv)>3 else 0); W=8
    A=[np.linalg.qr(rng.normal(size=(2*D,D)))[0].reshape(2,D,D) for _ in range(W)]; f=np.linalg.qr(rng.normal(size=(16,16)))[0]; G=np.linalg.qr(rng.normal(size=(256,256)))[0]
    mine=Circuit(StripState(A),f,G).energy(); print('brute force              %.12f'%mine)
    sp=importlib.util.spec_from_file_location('entry',path); m=importlib.util.module_from_spec(sp); sp.loader.exec_module(m); lines=[]
    top=m.certified_upper(A,np.eye(D),(f,G),[m.rot(1),m.rot(-1),m.rot(-1)],log=lambda *a:lines.append(' '.join(map(str,a)))); print('\n'.join(lines)); print('certified upper end      %.12f'%top)
    e=float([l for l in lines if 'energy per site' in l][0].split('energy per site')[1].split(',')[0]); print('difference %.2e'%(e-mine)); assert abs(e-mine)<2e-8 and top>=mine
