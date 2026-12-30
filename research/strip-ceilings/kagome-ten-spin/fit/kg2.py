"""two layers: thin four-spin gate Q on B(1),A(2) below and A(1),B(1) above the seam (between blocks), then the ten-spin gate G on every block"""
from kg import *
T4=total_spin(4); V4=torch.cat([v[m] for _,v in T4 for m in range(len(v))],1); N4=[v.shape[2] for _,v in T4]      # 2,3,1
def gate4(q):
    out=[]; i=0
    for m in N4:
        A=torch.zeros(m,m,dtype=T64); k=m*(m-1)//2
        if k: t=torch.triu_indices(m,m,1); A=A.index_put((t[0],t[1]),q[i:i+k]); A=A-A.T
        i+=k; out.append(torch.linalg.matrix_exp(A))
    return V4@torch.block_diag(*[r for (J,_),r in zip(T4,out) for _ in range(J+1)])@V4.T
class Seam2(Seam):
    """spin order in a block: LOW a0 b0 a1 c1 b1, HIGH b-1 a0 c0 b0 a1 (the first is touched by the left Q, the last by the right one)"""
    def __init__(S,H=4):
        lat=S.lat=Kagome(H); n=S.n=lat.n; S.H=H; h=H-1; w=lat.where; S.N=10; k1=lambda s: w(s)[1]
        low=[(0,h,0),(0,h,1),(1,h,0),(1,h,2),(1,h,1)]; up=[(-1,H,1),(0,H,0),(0,h,2),(0,H,1),(1,H,0)]; S.sites=low+up; Z=Seam(H,0); old=Z.sites; S.map=[S.sites.index(s) for s in old]      # old spin -> new spin
        m=S.map; S.inb=[(m[i],m[j]) for i,j in Z.inb]; S.cross=[(m[i],m[j]) if b>0 else (m[j],m[i]) for i,j,b in Z.cross]; S.inner=[(m[i],v) for i,v in Z.inner]; S.plain=Z.plain; S.h=torch.tensor(sum(su2.dots(10,[p]) for p in S.inb))
        sh=lambda s,t:(s[0]+2*t,s[1],s[2]); lo7=[(-1,h,1)]+low+[(2,h,0)]; up7=[(-1,H,0)]+up+[(1,H,1)]
        K={'L':[(-1,h,1)]+low+[sh(s,1) for s in low]+[(4,h,0)],'U':[(-1,H,0)]+up+[sh(s,1) for s in up]+[(3,H,1)]}
        for i,v in S.inner: K['i',i,v]=(lo7 if i<5 else up7)+[v]
        S.keys={}
        for q,ss in K.items(): p=[k1(s) for s in ss]; m0=min(p)//n*n; S.keys[q]=[x-m0 for x in p]
        S.sorted={k:tuple(sorted(v)) for k,v in S.keys.items()}; S.perm={k:[S.sorted[k].index(p) for p in v] for k,v in S.keys.items()}
    def reorder(S,G):
        """a gate given in the spin order of kg.Seam -> this order"""
        inv=[S.map.index(i) for i in range(10)]; return G.reshape([2]*20).permute(*inv,*[10+i for i in inv]).reshape(1024,1024)
    def dens(S,E):
        O={}
        for q in S.keys: X=mf.density(E[q],S.ops[q],len(S.keys[q])).permute(S.perm[q]); O[q]=X.reshape(4096,4096) if q in ('L','U') else X.reshape(4**7,4)@SZ4
        return O
    def compress(S,O,R=None,tol=1e-4):
        """O['L'] ~ U core V^T with fixed U, V"""
        P={}
        for q in 'LU': u,s,v=torch.svd_lowrank(O[q].detach(),q=min(500,R or 500),niter=3); k=int((s>tol*s[0]).sum()); P[q]=(u[:,:k],v[:,:k]); P[q+'s']=(k,float(torch.linalg.norm(O[q].detach()-(u[:,:k]*s[:k])@v[:,:k].T)))
        return P
    def small(S,O):
        t=[torch.ones(1,dtype=T64)]
        for _ in range(5): t.append(torch.outer(t[-1],TR_).reshape(-1))
        return {q:O[q].reshape(4**6,4,4**5)@t[5] for q in 'LU'}      # [seven spins]: outer, block, first spin of the next block
    def energy(S,O,G,Q,P):
        q=Q.reshape([2]*8); q2=torch.einsum('abcdefgh,ijklmnop->aibjckdlemfngoho'[:0] or 'abcdefgh,ijklmnop->aibjckdlemfngohp',q,q)      # out: b1 a2 a1' b1' ; in: same (bra, ket)
        q2=q2.reshape([4]*8); one=TR_
        ql=torch.einsum('a,c,abcdefgh->bdefgh',one,one,q2).reshape(4,4,16,16)     # left Q: traced b-1, a-1'; stays a0, b-1' ; in (b-1,a0) (a-1',b-1')
        qr=torch.einsum('b,d,abcdefgh->acefgh',one,one,q2).reshape(4,4,16,16)     # right Q: stays b1, a1' ; in (b1,a2) (a1',b1')
        def D(l,u):
            l=l.reshape(16,64,16); u=u.reshape(16,64,16); x=torch.einsum('abxy,xmr->abymr',ql,l); x=torch.einsum('abymr,cdrs->abymcds',x,qr); x=x.permute(0,3,4,1,5,2,6).reshape(4*64*4*16,256); u=u.permute(0,2,1).reshape(256,64)
            return (x@u).reshape(4*64*4,4,4,64).permute(0,1,3,2).reshape(1024,1024)
        s=S.small(O); l1,u1=s['L'].reshape(-1),s['U'].reshape(-1); Z={}
        def X(i):
            if i not in Z: Z[i]=supop(G.T@(zdiag(10,i)[:,None]*G),5,5)
            return Z[i]
        e=(supop(G.T@(S.h@G),5,5)*D(l1,u1)).sum()
        for i,v in S.inner: e=e+3*(X(i)*(D(O['i',i,v],u1) if i<5 else D(l1,O['i',i,v]))).sum()
        cL=P['L'][0].T@O['L']@P['L'][1]; cU=P['U'][0].T@O['U']@P['U'][1]
        AL=(P['L'][0]@cL).reshape(16,64,4,-1); AU=(P['U'][0]@cU).reshape(16,64,4,-1); BL=P['L'][1].reshape(4,64,16,-1); BU=P['U'][1].reshape(4,64,16,-1)
        r,t=AL.shape[3],AU.shape[3]
        TL=torch.einsum('abxy,xmir->ambyir',ql,AL).reshape(1024,16*4*r)      # (a0o,mid,b'o) ; (u16,b1i,r)
        TRr=torch.einsum('cdxy,imxr->cmdyir',qr,BL).reshape(1024,16*4*r)     # (b1o,mid,a1'o) ; (u16,a2i,r)
        AU_=AU.reshape(1024,4*t); BU_=BU.permute(2,1,0,3).reshape(1024,4*t); q4=q2.permute(0,4,2,6,1,5,3,7).reshape(256,256)      # (b1o b1i a1'o a1'i ; a2o a2i b1'o b1'i)
        for i,j in S.cross:
            x=X(i).reshape(256,4,4,256).permute(1,3,0,2).reshape(1024,1024)      # (b1o ; mid',a1'o) ; (a0o mid ; b'o)
            y=(x@TL).reshape(4,64,4,16,4,r).permute(0,2,4,5,3,1).reshape(4*4*4*r,1024)@AU_; Y=y.reshape(4,4,4,r,4,t).permute(0,2,1,4,3,5).reshape(256,r*t)
            x=X(j).reshape(4,64,4,4,64,4).permute(0,3,4,2,1,5).reshape(1024,1024)      # (a2o ; b1'o,mid') ; (b1o,mid ; a1'o)
            y=(x@TRr).reshape(4,4,64,16,4,r).permute(0,1,4,5,3,2).reshape(4*4*4*r,1024)@BU_; W=y.reshape(4,4,4,r,4,t).permute(0,2,1,4,3,5).reshape(256,r*t)
            e=e+3*(Y*(q4@W)).sum()
        return e
