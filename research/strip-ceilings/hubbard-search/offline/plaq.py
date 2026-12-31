"""two four-row strips (translates of each other) joined at both seams by one layer of 2x2 gates"""
from gates import *
from run1 import cluster as geom
def symbasis(n):
    """S (4^n x 4^n): columns grouped as [(N,J), multiplicity, m]; first site first"""
    cur={(0,0):np.ones((1,1,1))}       # (4^i, mult, m)
    idx={0:[(0,0)],1:[(1,1),(2,-1)],2:[(3,0)]}
    for i in range(n):
        new={}
        for (N,J),v in cur.items():
            for s in (0,1,2):
                for J2 in range(abs(J-JS[s]),J+JS[s]+1,2):
                    w=np.zeros((v.shape[0],4,v.shape[1],J2+1))
                    for z,mm in idx[s]:
                        for a,m in enumerate(ms(J)):
                            for b,m2 in enumerate(ms(J2)):
                                c=cg(J,m,JS[s],mm,J2,m2)
                                if c: w[:,z,:,b]+=c*v[:,:,a]
                    new.setdefault((N+s,J2),[]).append(w.reshape(4*v.shape[0],v.shape[1],J2+1))
        cur={q:np.concatenate(l,1) for q,l in new.items()}
    return cur
SB={q:torch.tensor(v) for q,v in symbasis(4).items()}
NPAR=sum(v.shape[1]*(v.shape[1]-1)//2 for v in SB.values())
def gate4(th):
    """orthogonal 256x256 matrix from NPAR parameters"""
    out=0.; a=0
    for q,v in SB.items():
        m=v.shape[1]; k=torch.zeros(m,m)
        if m>1:
            i,j=torch.triu_indices(m,m,1); z=m*(m-1)//2; k=k.index_put((i,j),th[a:a+z]); a+=z; k=torch.matrix_exp(k-k.T)
        else: k=torch.ones(1,1)
        out=out+torch.einsum('xam,ab,ybm->xy',v,k,v)
    return out
P2=torch.tensor([(-1.)**(PAR[i]+PAR[j]) for i in range(4) for j in range(4)])      # parity of two sites
f4=[[torch.tensor(x) for x in y] for y in ferm(4)]; N4=[sum(x.T@x for x in y) for y in f4]; D4=[y[0].T@y[0]@y[1].T@y[1] for y in f4]
class Seams:
    """A row 3 = sites 24..31, row 0 = 0..7 of the same strip state for both strips. plaquette (a1,a2,b1,b2): a in the upper row 3, b in row 0 of the next strip"""
    def __init__(S,f,cols=((0,1),(2,3),(4,5),(6,7)),proc=3):
        S.cols=cols; need=[]
        for i,c in enumerate(cols):
            for r in (24,0):
                need.append(tuple(r+x for x in c)); d=cols[(i+1)%len(cols)]; need.append(tuple(sorted(r+x for x in c+d)))
                for x in c: need.append(tuple(sorted([r+y for y in c]+[(16 if r else 8)+x])))
        need=sorted(set(need)); global _CH; import gates; gates._CH=Chain(load(f)); st=load(f); S.E0=None
        with Pool(proc) as p: V=dict(p.imap_unordered(_dens,[(None,c) for c in need]))
        S.R={c:torch.tensor(rho(V[c],len(c))) for c in need}
    def energy(S,Gs,parts=False):
        """change of the total energy (both seams of the 8x8 cell) relative to the product of strips, per plaquette list Gs"""
        e_in=e_row=e_ver=0.; n=len(S.cols); X={}
        z2=lambda R: R.reshape(4**2,4**2)
        for i,c in enumerate(S.cols):
            G=Gs[i]; ra=S.R[tuple(24+x for x in c)]; rb=S.R[tuple(c)]
            hs=sum(-(x+x.T) for x in (sum(f4[0][z].T@f4[2][z] for z in (0,1)),sum(f4[1][z].T@f4[3][z] for z in (0,1)),sum(f4[0][z].T@f4[1][z] for z in (0,1)),sum(f4[2][z].T@f4[3][z] for z in (0,1))))+8*sum(D4)
            O=G.T@hs@G; e_in=e_in+torch.einsum('abcd,ac,bd->',O.reshape(16,16,16,16),ra,rb)
            # vertical bonds inside the strips: row 3 with row 2 (row 2 first in the order), row 0 with row 1 (row 1 last)
            for k,x in enumerate(c):
                for z in (0,1):
                    C=(G.T@f4[k][z]@G).reshape(16,16,16,16); q=torch.einsum('abcd,bd->ac',C,rb); cd=torch.tensor(ferm(1)[0][z].T*((-1.)**PAR)[None,:])
                    e_ver=e_ver-2*torch.einsum('su,ac,sauc->',cd,q,S.R[tuple([16+x]+[24+y for y in c])].reshape(4,16,4,16))
                    C=(G.T@f4[2+k][z]@G).reshape(16,16,16,16); q=torch.einsum('a,abcd,ac->bd',P2,C,ra); cd=torch.tensor(ferm(1)[0][z].T)
                    e_ver=e_ver-2*torch.einsum('b,bd,su,bsdu->',P2,q,cd,S.R[tuple(list(c)+[8+x])].reshape(16,4,16,4))
        for i,c in enumerate(S.cols):
            j=(i+1)%n; d=S.cols[j]
            # neighbours along the ring: last site of c with first site of d
            for row in (0,1):
                e_row=e_row-2*S.ring(Gs[i],Gs[j],c,d,row)
        return (e_in,e_ver,e_row) if parts else e_in+e_ver+e_row
    def ring(S,Gi,Gj,c,d,row):
        """sum over spin of <c+ (site 2 of pair c) c (site 1 of pair d)> in row 3 (row=0) or row 0 (row=1)"""
        sg=c[0]<d[0]; e=0.
        A=tuple(sorted(24+x for x in c+d)); B=tuple(sorted(c+d)); ra=S.R[A].reshape(16,16,16,16); rb=S.R[B].reshape(16,16,16,16)      # (p,q;p',q') pairs in site order
        MA=ra.permute(0,2,1,3).reshape(256,256); MB=rb.permute(0,2,1,3).reshape(256,256)
        for z in (0,1):
            X=Gi.T@f4[2*row+1][z].T@Gi; Y=Gj.T@f4[2*row][z]@Gj       # creation on c, annihilation on d
            if sg: F1,F2,s=X,Y,1.
            else: F1,F2,s=Y,X,-1.                                       # first operator in site order; X Y = -Y X
            # F1 on pair 1 (a12,b12), F2 on pair 2 (a34,b34), order a12 a34 b12 b34. F1 F2 as (a12: alpha1 P)(a34: P^{b1} alpha2)(b12: beta1 P^{b2})(b34: beta2)
            x=F1.reshape(16,16,16,16).permute(0,2,1,3); y=F2.reshape(16,16,16,16).permute(0,2,1,3)      # (a a')(b b')
            pb=(P2[:,None]*P2[None,:]).reshape(256)                       # parity of an operator |i><j| on two sites
            right=P2[None,:].expand(16,16).reshape(256); left=P2[:,None].expand(16,16).reshape(256)
            x=x.reshape(256,256); y=y.reshape(256,256); odd=(1-pb)/2; ev=(1+pb)/2
            # split by the parity of beta1, beta2
            for o1 in (0,1):
                for o2 in (0,1):
                    if (1-o1+1-o2)%2: continue                           # the part in row A must be even: alpha1, alpha2 both odd or both even
                    x1=(x*(odd if o1 else ev)[None,:])*right[:,None]; y1=y*(odd if o2 else ev)[None,:]
                    if o1: y1=y1*left[:,None]
                    if o2: x1=x1*right[None,:]
                    e=e+s*((x1.T@MA@y1)*MB).sum()
        return e
from gates import _dens
