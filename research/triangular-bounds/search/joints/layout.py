"""Energy of strips joined by two layers of gates: f on (B,T) of columns 2k, 2k+1 first, then G on the eight spins (b,B,T,t) of columns 2k+1, 2k+2.
Works with operator words and the projected edges of edges.py; differentiable.  FG(cellA,cellB,topEdge,bottomEdge).energy(f,G) is the energy per site."""
from edges import *
import torch.utils.checkpoint
P4=torch.stack(PS)      # (4,2,2)
def to_words(M,n):      # operator on n spins (2^n x 2^n) -> coefficients c[w1..wn], M = sum c W ; words 1,X,Z,J, tr(W'W)=2^n
    M=M.reshape([2]*(2*n))
    for k in range(n): M=torch.tensordot(M,P4/2,([0,n-k],[1,2]))       # contracts leg k (row) and its column partner, appends the word index
    return M
class FG:
    def __init__(S,cA,cB,eA,eB):
        S.W=W=cA.W; S.na,S.nb=eA.n,eB.n; cor=lambda p,q,M:sum(float(M[a,b])*two(cA,p,q,SO[a],SO[b]) for a in range(3) for b in range(3) if M[a,b]!=0)
        S.bulk=2*(sum(cor((0,y),(1,y),Mh) for y in range(2,W-2))+sum(cor((0,y-1),(0,y),Mv)+cor((0,y),(1,y-1),Md) for y in range(3,W-2)))
        S.EA=eA.E; S.EB=eB.E.transpose(3,4); S.lA,S.rA,S.lB,S.rB=eA.l,eA.r,eB.r,eB.l       # E[r,b,B][i,j]; E[s,t,T][i,j]
        k4=lambda *o:torch.kron(torch.kron(torch.kron(o[0],o[1]),o[2]),o[3]); I=torch.eye(2,dtype=D64); S.s=[[k4(*[o if j==i else I for j in range(4)]) for o in SO] for i in range(4)]; I16=torch.eye(16,dtype=D64); s=S.s
        S.V=sum(float(Mv[a,c])*s[i][a]@s[i+1][c] for i in range(3) for a in range(3) for c in range(3) if Mv[a,c]!=0)
        S.HR=[[sum(float(Mh[a,c])*s[i][c] for c in range(3))+(sum(float(Md[a,c])*s[i-1][c] for c in range(3)) if i else 0) for a in range(3)] for i in range(4)]      # partner on the right column of S_a(i) on the left one
        S.Hin=sum(torch.kron(s[i][a],S.HR[i][a]) for i in range(4) for a in range(3))+torch.kron(S.V,I16)+torch.kron(I16,S.V)
        S.Vb=[sum(float(Mv[a,c])*s[0][c] for c in range(3)) for a in range(3)]; S.Db=[sum(float(Md[c,a])*s[0][c] for c in range(3)) for a in range(3)]      # partner of S_a(r_x) in column x; of S_a(r_{x+1}) in column x
        S.Vt=[sum(float(Mv[c,a])*s[3][c] for c in range(3)) for a in range(3)]; S.Dt=[sum(float(Md[a,c])*s[3][c] for c in range(3)) for a in range(3)]      # partner of S_a(s_x) in column x; of S_a(s_x) in column x+1
    def energy(S,f,G,parts=False):
        I16=torch.eye(16,dtype=D64); con=torch.einsum; EA0,EB0=S.EA[0],S.EB[0]        # [b,B][i,j], [t,T][i,j]
        # superoperator of f on words: value of output word (B2',T2',B3',T3') as a sum of input words: f' (W') f
        K=torch.stack([torch.kron(a,b) for a in PS for b in PS]); ff=f.reshape(4,4,4,4)      # f on (B2,T2,B3,T3)
        W4=torch.stack([torch.kron(a,b) for a in K for b in K]); X=f.T@W4@f; F=torch.einsum('wab,vab->wv',X,W4)/16; F=F.reshape(16,16,16,16)      # F[out2,out3,in2,in3], words (B,T)
        # columns 0,1 with f01, column 0 traced: L1[iA,iB; b1,B1',T1',t1]
        a=con('i,bij->bj',S.lA,EA0[0]); b=con('i,bij->bj',S.lB,EB0[0])          # column 0: b0,t0 traced, words B0, T0
        F1=F[0].reshape(16,4,4,4,4)      # [out3=(B1'T1')][in2=(B0,T0)][in3=(B1,T1)]
        L1=con('oxyuv,xi,yk,buij,tvkl->jlbot',F1,a,b,EA0,EB0).reshape(S.na,S.nb,4,4,4,4)      # b1, B1', T1', t1
        # columns 2,3 with f23, column 3 traced, seen from the right: R2[iA,iB; b2,B2',T2',t2]
        a=con('bij,j->bi',EA0[0],S.rA); b=con('bij,j->bi',EB0[0],S.rB); F2=F[:,0].reshape(16,4,4,4,4)
        R2=con('ouvxy,xj,yl,buij,tvkl->ikbot',F2,a,b,EA0,EB0).reshape(S.na,S.nb,4,4,4,4)
        # inside a pair (1,2)
        h=to_words(G.T@S.Hin@G,8).reshape(256,256); rho=con('ijx,ijy->xy',L1.reshape(S.na,S.nb,256),R2.reshape(S.na,S.nb,256)); one=(h*rho).sum()
        # across (2,3): X_op from the left, Y_op from the right
        idx=[(i,a) for i in range(4) for a in range(3)]; L1f=L1.reshape(-1,256)
        def left(ops):      # operators on column 2, conjugated with G; -> X[op; j,l ; (B2',T2') ; (B2,T2)]
            c=torch.stack([to_words(G.T@torch.kron(I16,o)@G,8).reshape(256,256) for o in ops]); x=(L1f@c.permute(1,0,2).reshape(256,-1)).reshape(S.na,S.nb,len(ops),4,4,4,4)       # b2,B2',T2',t2
            return con('ikobpqt,buij,tvkl->ojlpquv',x,EA0,EB0).reshape(len(ops),S.na,S.nb,16,16)
        # right object on column 3 with f45 and column 4..5
        def right(ops,A3=None,B3=None):      # operators on column 3 -> Y[op; i,k ; (B3',T3') ; (B3,T3)] at the cut left of column 3
            c=torch.stack([to_words(G.T@torch.kron(o,I16)@G,8).reshape(256,256) for o in ops]); y=(R2.reshape(-1,256)@c.permute(2,0,1).reshape(256,-1)).reshape(S.na,S.nb,len(ops),4,4,4,4)     # column 3: b3,B3',T3',t3 ; bonds right of column 3
            return con('jlobpqt,buij,tvkl->oikpquv',y,EA0 if A3 is None else A3,EB0 if B3 is None else B3).reshape(len(ops),S.na,S.nb,16,16)
        Fm=F.permute(0,2,1,3)        # out2,in2,out3,in3
        XL=left([S.s[i][a] for i,a in idx]); YR=right([S.HR[i][a] for i,a in idx]); two_=con('oijpu,pumw,oijmw->',XL,Fm,YR)
        tot=one+two_; out=torch.zeros((),dtype=D64)
        # outer bonds: r and s rows. words on r: E[1+a] has operators X,Z,J = 2 S
        for a in range(3):
            EAr,EBs=S.EA[1+a]/2,S.EB[1+a]/2
            # column 1 and column 2 finished operators; pair densities with r (s) inserted
            for col in (1,2):
                oV=torch.kron(S.Vb[a],I16) if col==1 else torch.kron(I16,S.Vb[a]); oT=torch.kron(S.Vt[a],I16) if col==1 else torch.kron(I16,S.Vt[a])
                cV=to_words(G.T@oV@G,8).reshape(256,256); cT=to_words(G.T@oT@G,8).reshape(256,256)
                if col==1: LA,LB=S.L1x(EAr,None,F),S.L1x(None,EBs,F); out=out+con('ijx,xy,ijy->',LA,cV,R2.reshape(S.na,S.nb,256))+con('ijx,xy,ijy->',LB,cT,R2.reshape(S.na,S.nb,256))
                else: RA,RB=S.R2x(EAr,None,F),S.R2x(None,EBs,F); out=out+con('ijx,xy,ijy->',L1.reshape(S.na,S.nb,256),cV,RA)+con('ijx,xy,ijy->',L1.reshape(S.na,S.nb,256),cT,RB)
            # diagonal: b_x with r_{x+1}: x=1 (r in column 2, inside the pair), x=2 (r in column 3)
            c1=to_words(G.T@torch.kron(S.Db[a],I16)@G,8).reshape(256,256); out=out+con('ijx,xy,ijy->',L1.reshape(S.na,S.nb,256),c1,S.R2x(EAr,None,F))
            X2=left([S.Db[a]]); Y3=right([I16],A3=EAr); out=out+con('oijpu,pumw,oijmw->',X2,Fm,Y3)
            # diagonal: s_x with t_{x+1}: x=1 (inside), x=2 (s in column 2, t in column 3)
            c2=to_words(G.T@torch.kron(I16,S.Dt[a])@G,8).reshape(256,256); out=out+con('ijx,xy,ijy->',S.L1x(None,EBs,F),c2,R2.reshape(S.na,S.nb,256))
            x=(L1f@to_words(G.T@G,8).reshape(256,256)).reshape(S.na,S.nb,4,4,4,4); X2=con('ikbpqt,buij,tvkl->jlpquv',x,EA0,EBs).reshape(1,S.na,S.nb,16,16); Y3=right([S.Dt[a]]); out=out+con('oijpu,pumw,oijmw->',X2,Fm,Y3)
        tot=(tot+out+S.bulk)/(2*S.W); return (tot,one,two_,out,S.bulk) if parts else tot
    def L1x(S,EA1,EB1,F):      # L1 with an operator on the third row of column 1
        con=torch.einsum; EA0,EB0=S.EA[0],S.EB[0]; a=con('i,bij->bj',S.lA,EA0[0]); b=con('i,bij->bj',S.lB,EB0[0]); F1=F[0].reshape(16,4,4,4,4)
        return con('oxyuv,xi,yk,buij,tvkl->jlbot',F1,a,b,EA0 if EA1 is None else EA1,EB0 if EB1 is None else EB1).reshape(S.na,S.nb,256)
    def R2x(S,EA2,EB2,F):
        con=torch.einsum; EA0,EB0=S.EA[0],S.EB[0]; a=con('bij,j->bi',EA0[0],S.rA); b=con('bij,j->bi',EB0[0],S.rB); F2=F[:,0].reshape(16,4,4,4,4)
        return con('ouvxy,xj,yl,buij,tvkl->ikbot',F2,a,b,EA0 if EA2 is None else EA2,EB0 if EB2 is None else EB2).reshape(S.na,S.nb,256)
