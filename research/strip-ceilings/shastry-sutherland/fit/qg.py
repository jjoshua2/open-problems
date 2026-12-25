"""Seam with two layers of eight-spin gates: Q on two neighbouring columns of different blocks (b d b' d' of block x, a c a' c' of block x+1), then G on every block (a b c d a' b' c' d').
A column index is (lower pair, upper pair), each pair 16 = 4 x 4 superoperator legs (2*bra+ket per spin). Densities of one strip's two edge rows: L12[cm,c0,c1,c2,c3,c4], one index of 16 per column."""
from link import *
def perm4():
    """flat index of a 16x16 matrix (bra, ket of four spins) for every (lower pair, upper pair) index"""
    x=np.arange(256).reshape([2]*8).transpose(0,4,1,5,2,6,3,7).reshape(-1); return torch.tensor(x)
P4=perm4(); q1=np.array([0,1,-1,0]); Q2=(q1[:,None]+q1).ravel()      # charge (bra - ket) of a pair; index 2*bra+ket: 1 -> bra up, ket down
Q4_=(Q2[:,None]+Q2).ravel(); NPT=sum(NP)
COL=(0,2,4,6,1,3,5,7)
def columns(X): return supop(X,4,4).reshape(*X.shape[:-2],*[4]*8).permute(*range(X.dim()-2),*[X.dim()-2+i for i in COL]).reshape(*X.shape[:-2],256,256)      # operator on a block -> [c0,c1]
def reversal():
    """linear map on the parameters: conjugation with the reversal of the eight spins (half turn of the seam)"""
    n=256; idx=np.array([int(format(i,'08b')[::-1],2) for i in range(n)]); S=torch.zeros(NPT,NPT,dtype=T64); i=0
    for (_,v),m,k in zip(TS,ND,NP):
        if k:
            R=torch.einsum('xa,xb->ab',v[0],v[0][idx]); t=torch.triu_indices(m,m,1)
            for j in range(k): A=torch.zeros(m,m,dtype=T64); A[t[0][j],t[1][j]]=1; A=A-A.T; B=R@A@R.T; S[i:i+k,i+j]=B[t[0],t[1]]
        i+=k
    return S
def _perm(first):
    """flat positions that turn sum_o Q[..]Q[..] = [o, o', i1, i1', i2, i2'] (16 each) into [column operator ; (first, second) lower ; (first, second) upper]"""
    x=torch.arange(256**3).reshape(256,256,256); x=x[P4][:,P4][:,:,P4].reshape(256,16,16,16,16); return x.permute(0,1,3,2,4).reshape(-1).clone()
PT=_perm(0)
class Edge:
    """compressed densities of the edge rows. tol: relative size of what is dropped on the outer legs"""
    def __init__(S,L12,U12,Lin,Uin,tol,dt=torch.float32,full=''):
        """Lin[j], Uin[j]: [cm,c0,c1,cp] with S^z of the inner spin j (lower: c, d of the next plaquette; upper: a, b)"""
        S.dt=dt; S.M=[]; S.A=[]; S.B=[]; S.C=[]; S.q=[]; tr=torch.tensor([1.,0,0,1.],dtype=T64); t2=torch.einsum('a,b->ab',tr,tr).reshape(-1); S.eight=[]; S.inn=[]
        for side,X,I in (('l',L12,Lin),('u',U12,Uin)):
            X=X.reshape(256,256,256); Y=torch.einsum('xmy,y->xm',X,torch.einsum('a,b->ab',t2,t2).reshape(-1)); I=[z.reshape(256,256) for z in I]
            t=0 if side in full else tol; a,qa=S.basis([X.reshape(256,-1),Y,*I],t); b,qb=S.basis([X.permute(2,0,1).reshape(256,-1)],t); c,qc=S.basis([Y.T]+[z.T for z in I],t)
            S.A.append(a.to(dt)); S.B.append(b.to(dt)); S.C.append(c.to(dt)); S.q.append((qa,qb)); S.M.append(torch.einsum('xr,xmy,ys->rms',a,X,b).to(dt)); S.eight.append((a.T@Y@c).to(dt)); S.inn.append([(a.T@z@c).to(dt) for z in I])
    @staticmethod
    def environments(L12,U12,Lin,Uin,p,g,first=3e-4,dt=torch.float32,prev=None):
        """densities of both sides on uncompressed legs and the derivative of the energy with respect to them (the other side compressed)"""
        out=[]
        for i,side in enumerate('lu'):
            F=Edge(L12,U12,Lin,Uin,first,dt,full=side) if prev is None else prev.project(L12,U12,Lin,Uin,side); lv=[F.M[i],F.eight[i],*F.inn[i]]; [x.requires_grad_(True) for x in lv]
            with torch.enable_grad(): x=energy(F,p[0].detach(),p[1].detach(),g,sym=False,fast='field'); x.backward()
            out.append(([x.detach().to(T64) for x in lv],[x.grad.to(T64) for x in lv],F.q[i][0],F.A[i].to(T64),float(x.detach())))
        return out
    @staticmethod
    def balanced(env,tol,dt=torch.float32,floor=0.):
        """bases that keep what matters for the energy with the gates used in env: densities and environments weighted together"""
        S=Edge.__new__(Edge); S.dt=dt; S.M=[]; S.A=[]; S.B=[]; S.C=[]; S.q=[]; S.eight=[]; S.inn=[]; S.into=[]
        for D,W,q,perm,_ in env:
            legs=[([D[0].reshape(256,-1)]+D[1:],[W[0].reshape(256,-1)]+W[1:]),([D[0].permute(2,0,1).reshape(256,-1)],[W[0].permute(2,0,1).reshape(256,-1)]),([x.T for x in D[1:]],[x.T for x in W[1:]])]
            (ain,aout,ka),(bin_,bout,kb),(cin,cout,kc)=[Edge.pair(a,b,q,tol,floor) for a,b in legs]
            S.into.append((perm@ain,perm@bin_,perm@cin)); S.A.append((perm@aout).to(dt)); S.B.append((perm@bout).to(dt)); S.C.append((perm@cout).to(dt)); S.q.append((ka,kb)); S.M.append(torch.einsum('xr,xmy,ys->rms',ain,D[0],bin_).to(dt)); S.eight.append((ain.T@D[1]@cin).to(dt)); S.inn.append([(ain.T@z@cin).to(dt) for z in D[2:]])
        return S
    def project(S,L12,U12,Lin,Uin,full):
        """the same bases with other densities; the side `full` is left uncompressed"""
        Q=Edge.__new__(Edge); dt=Q.dt=S.dt; Q.M=[]; Q.A=[]; Q.B=[]; Q.C=[]; Q.q=[]; Q.eight=[]; Q.inn=[]; tr=torch.tensor([1.,0,0,1.],dtype=T64); t2=torch.einsum('a,b->ab',tr,tr).reshape(-1); t4=torch.einsum('a,b->ab',t2,t2).reshape(-1)
        for i,(side,X,I) in enumerate((('l',L12,Lin),('u',U12,Uin))):
            X=X.reshape(256,256,256); Y=X@t4; I=[z.reshape(256,256) for z in I]
            if side in full: e,q=Edge.basis([X],0); a=b=c=e; Q.A.append(e.to(dt)); Q.B.append(e.to(dt)); Q.C.append(e.to(dt)); Q.q.append((q,q))
            else: a,b,c=S.into[i]; Q.A.append(S.A[i]); Q.B.append(S.B[i]); Q.C.append(S.C[i]); Q.q.append(S.q[i])
            Q.M.append(torch.einsum('xr,xmy,ys->rms',a,X,b).to(dt)); Q.eight.append((a.T@Y@c).to(dt)); Q.inn.append([(a.T@z@c).to(dt) for z in I])
        return Q
    @staticmethod
    def pair(Ms,Ws,q,tol,floor=0.):
        """oblique projector from densities Ms and environments Ws: (into the densities, into the gates, charges)"""
        G1=G2=0
        for M,W in zip(Ms,Ws): h=M@M.T; l=float(torch.linalg.eigvalsh(h)[-1].clamp_min(1e-30)); G1=G1+h/l; G2=G2+W@W.T*l
        if floor: G2=G2+floor**2*float(torch.linalg.eigvalsh(G2)[-1])*torch.eye(256,dtype=T64)
        res=[]
        for c in range(-4,5):
            ix=np.flatnonzero(q==c); f=lambda G: (lambda e,u: u*e.clamp_min(0).sqrt())(*torch.linalg.eigh(G[ix][:,ix])); R1,R2=f(G1),f(G2); u,s,v=torch.linalg.svd(R1.T@R2); res.append((c,ix,R1,R2,u,s,v))
        top=max(float(x[5][0]) for x in res); a,b,k=[],[],[]
        for c,ix,R1,R2,u,s,v in res:
            n=int((s>tol*top).sum())
            if n: x=torch.zeros(256,n,dtype=T64); y=x.clone(); x[ix]=R2@v[:n].T/s[:n].sqrt(); y[ix]=R1@u[:,:n]/s[:n].sqrt(); a.append(x); b.append(y); k+=[c]*n
        return torch.cat(a,1),torch.cat(b,1),np.array(k)
    @staticmethod
    def basis(Ms,tol):
        out=[]; q=[]; G=0
        if tol==0:
            ix=[np.flatnonzero(Q4_==c) for c in range(-4,5)]; return torch.eye(256,dtype=Ms[0].dtype)[:,np.concatenate(ix)],np.concatenate([[c]*len(i) for c,i in zip(range(-4,5),ix)])
        for M in Ms: g=(M@M.T).detach(); G=G+g/float(torch.linalg.eigvalsh(g)[-1].clamp_min(1e-30))
        top=float(torch.linalg.eigvalsh(G)[-1])
        for c in range(-4,5):
            ix=np.flatnonzero(Q4_==c); e,u=torch.linalg.eigh(G[ix][:,ix]); k=(e>tol**2*top).nonzero().ravel()
            if len(k): z=torch.zeros(256,len(k),dtype=M.dtype); z[ix]=u[:,k]; out.append(z); q+=[c]*len(k)
        return torch.cat(out,1),np.array(q)
IP4=torch.argsort(P4)
def part(q,A,B):
    """both copies of a gate around the bases A (lower strip) and B (upper strip), traced over the outer column -> [column that stays, A, B]"""
    r,s=A.shape[1],B.shape[1]
    if r*s>4000:
        T=torch.einsum('xoij,xpkl->opikjl',q.reshape(16,16,16,16),q.reshape(16,16,16,16)).reshape(-1)[PT].reshape(256,256,256); return torch.einsum('orn,ns->ors',torch.einsum('omn,mr->orn',T,A),B)
    a=A[IP4].reshape(4,4,4,4,r); b=B[IP4].reshape(4,4,4,4,s); t=torch.einsum('xoabcd,acegr->xobdegr',q,a); u=torch.einsum('xobdegr,xpehgk->obdphkr',t,q); return torch.einsum('obdphkr,bdhks->oprs',u,b).reshape(256,r,s)[P4]
def energy(E,pq,pg,g=.68,sym=False,parts=False,only=None,fast=False):
    """energy of all touched bonds per column pair; sym: use the half turn (lower half counted twice)"""
    dt=E.dt; G=gate(rot(pg)); Q=gate(rot(pq)); q4=Q.reshape(16,16,16,16).to(dt); w=lambda z: g if z=='g' else 1.; out={}
    ql=q4.reshape(16,16,4,4,4,4); qr=ql.transpose(0,1)      # first index: the output that is traced
    XS=columns(torch.einsum('xa,kx,xb->kab',G,Z8,G)).to(dt)
    Fl=part(ql,E.A[0],E.A[1]); F8=part(qr,E.C[0],E.C[1]); (qa,qb),(qc,qd)=E.q; nr,ns,nR,nS=len(qa),len(qc),len(qb),len(qd); Ml,Mu=E.M
    def D8(l,u): x=torch.einsum('ors,rp->osp',Fl,l); x=torch.einsum('osp,sq->opq',x,u); return x.reshape(256,-1)@F8.reshape(256,-1).T
    l,u=E.eight; D=D8(l,u)
    for z in '1g': out['block',z]=(columns(G.T@H8[z]@G).to(dt)*D).sum()
    side=[('l',0,{'g':0}),('l',1,{'g':1,'1':0})]+([] if sym else [('u',6,{'g':0,'1':1}),('u',7,{'g':1})])
    Di={('l',j):D8(E.inn[0][j],u) for j in (0,1)}
    if not sym: Di.update({('u',j):D8(l,E.inn[1][j]) for j in (0,1)})
    for s,i,W in side:
        for z,j in W.items(): out['next',z]=out.get(('next',z),0)+(2 if sym else 1)*3*(XS[i]*Di[s,j]).sum()
    if only=='small': return sum(w(z)*v for (n,z),v in out.items())
    Fr=part(qr,E.B[0],E.B[1])
    pairs=RIGHT if sym else RIGHT+[(4+a,4+b,c) for a,b,c in RIGHT]; f=2 if sym else 1
    ix=INVS; Mm=Ml[:,ix].reshape(nr,16,16,nR); Mp=Mu[:,ix].reshape(ns,16,16,nS); K=[Q.to(dt).reshape(16,16,4,4,4,4).permute(0,2,4,1,3,5).reshape(256,256)[ROW[n]][:,COLU[n]] for n in range(9)]
    sl=lambda q: {int(c):slice(int(np.flatnonzero(q==c)[0]),int(np.flatnonzero(q==c)[-1])+1) for c in np.unique(q)}
    if fast=='field': import sidefield
    elif fast:
        import fastside
        if not hasattr(E,'cst'): E.cst=fastside.Const(Mm,Mp,sl(qa),sl(qc),sl(qb),sl(qd))
    for i in sorted({a for a,b,c in pairs}):
        Y=torch.einsum('oc,ors->rsc',XS[i],Fl)[:,:,ix].reshape(nr,ns,16,16)
        for z,lst in ([(z,[(j,1.)]) for a,j,z in pairs if a==i] if parts else [('t',[(j,w(z)) for a,j,z in pairs if a==i])]):
            Z=torch.einsum('co,ors->rsc',sum(c*XS[j] for j,c in lst),Fr)[:,:,ix].reshape(nR,nS,16,16); out['side',z]=out.get(('side',z),0)+f*3*(sidefield.SideF.apply(Y,Z,Mm,Mp,(sl(qa),sl(qc),sl(qb),sl(qd)),*K) if fast=='field' else fastside.Side.apply(Y,Z,E.cst,*K) if fast else side_(Y,Mm,Z,Mp,K,sl(qa),sl(qc),sl(qb),sl(qd)))
    if parts: return {z:sum(v for (n,y),v in out.items() if y==z) for z in '1g'}
    return sum((w(z) if z!='t' else 1.)*v for (n,z),v in out.items())
NU=np.array([bin(k).count('1') for k in range(16)]); SO=np.argsort(NU,kind='stable'); OFF=[0,1,5,11,15,16]; PC=[slice(OFF[k],OFF[k+1]) for k in range(5)]; SZ_=[1,4,6,4,1]      # sixteen states of four spins, sorted by the number of up spins
_inv=torch.argsort(P4).reshape(16,16)[SO][:,SO].reshape(-1); INVS=_inv      # column operator index -> sorted (bra, ket)
def _rows(sign):
    """for every value n-4 of the conserved number: positions (state of the outputs)*16 + (state of the inputs), ordered by the number of up spins of the outputs"""
    out=[]
    for n in range(9):
        N=(n-4)*sign; l=[]
        for al in range(5):
            be=al-N
            if 0<=be<5: l+=[int(SO[x])*16+int(SO[y]) for x in range(OFF[al],OFF[al+1]) for y in range(OFF[be],OFF[be+1])]
        out.append(torch.tensor(l))
    return out
ROW,COLU=_rows(1),_rows(-1)
def blocks(A,B,sr,left,right,N1,N2,ca,cb):
    """sum_r A[r,s; a,b] B[r; i,j; t] for fixed charges of s and t, on the sector (N1, N2) of (a,i), (b,j) -> [rows, columns, s*t]. left: slices of r by charge; ca: charge of s"""
    rows=[]
    for al in range(5):
        i=al-N1
        if not 0<=i<5: continue
        cols=[]
        for be in range(5):
            j=be-N2
            if not 0<=j<5: continue
            c=-ca-CH*(al-be); n=SZ_[al]*SZ_[i]; m=SZ_[be]*SZ_[j]; P=(sr.stop-sr.start)*(right.stop-right.start)
            if c not in left: cols.append(A.new_zeros(n,m,P)); continue
            cols.append(torch.einsum('rsab,rijt->aibjst',A[left[c],sr][:,:,PC[al],PC[be]],B[left[c]][:,PC[i],PC[j]][...,right]).reshape(n,m,P))
        rows.append(torch.cat(cols,1))
    return torch.cat(rows,0)
CH=-1
def side_(Y,Mm,Z,Mp,K,la,lc,lb,ld):
    tot=0; Zt=Z.transpose(0,1); Mt=Mp.permute(3,1,2,0)
    for cs,s_ in lc.items():
        for ct,t_ in lb.items():
            q=ct-cs
            for n in range(9):
                m=n+q
                if not 0<=m<9: continue
                W=blocks(Y,Mm,s_,la,t_,n-4,m-4,cs,ct); U=blocks(Zt,Mt,t_,ld,s_,-(n-4),-(m-4),ct,cs)      # U: [rows, cols, t*s]
                P=W.shape[2]; ns_,nt_=s_.stop-s_.start,t_.stop-t_.start; x=(K[n].T@W.reshape(len(W),-1)).reshape(K[n].shape[1],W.shape[1],P); x=torch.einsum('abp,bc->acp',x,K[m]); tot=tot+(x.reshape(-1,ns_,nt_)*U.reshape(-1,nt_,ns_).transpose(1,2)).sum()
    return tot
def pin():
    """input matrix index of Q (bra, ket of b d b' d' a c a' c') -> [(b d)(a c) lower ; (b' d')(a' c') upper] superoperator legs"""
    x=np.arange(65536).reshape([2]*16); p=[]
    for s in (0,1,4,5,2,3,6,7): p+=[s,8+s]
    return torch.tensor(x.transpose(p).reshape(-1))
PIN=pin()
