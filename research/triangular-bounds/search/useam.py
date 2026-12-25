from ucert import *
def polar(G):
    """nearest orthogonal matrix of a 16x16 gate, to rounding"""
    for _ in range(60): G=1.5*G-.5*G@(G.T@G)
    e=float(np.abs(G.T@G-np.eye(16)).max()); assert e<1e-14; return G
def superop(G):
    """density -> G density G^T, legs (4 out, 4 in), each leg 2*bra+ket"""
    X=np.einsum('ab,cd->acbd',G,G).reshape([2]*16); p=[]
    for k in (0,8): p+=[q for i in range(4) for q in (k+i,k+4+i)]
    return X.transpose(p).reshape([4]*8)
def seam_energy(ch,gates,bonds,log=print):
    """Energy of two columns of the bonds that touch rows 0, 1, W-2, W-1, after the gate circuit, and an error bound.
    Rows are called b, B (top two rows of a strip) and T, t (bottom two rows of the strip above). Circuit, first to
    last: g on (B,T) of columns 2k, 2k+1;  f on (B,T) of columns 2k-1, 2k;  c1 / c2 on (b,B,T,t) of odd / even columns."""
    W=ch.W; h,v,d=bonds; B,b,r=W-1,W-2,W-3; tr=np.array([1.,0,0,1.]); O=np.array([o.reshape(4) for o in OPS])
    con=lambda spec,*x: np.einsum(spec,*x,optimize=True)
    Sg,Sf,S1,S2=[superop(polar(np.asarray(g,np.float64))) for g in gates]
    gl=con('abcdefgh,a,b->cdefgh',Sg,tr,tr); gr=con('abcdefgh,c,d->abefgh',Sg,tr,tr)       # one output column traced out
    fl=con('abcdefgh,a,b->cdefgh',Sf,tr,tr); fr=con('abcdefgh,c,d->abefgh',Sf,tr,tr)
    def bond(Y,i,j,M):
        e='abcdefgh'; R=np.einsum(e+','+','.join(c for k,c in enumerate(e) if k not in (i,j))+'->'+e[i]+e[j],Y,*[tr]*6)
        return float(np.einsum('ij,ai,bj,ab->',R,O,O,M))
    def across(Y): return sum(bond(Y,i,4+i,h) for i in range(4))+sum(bond(Y,i+1,4+i,d) for i in range(3))
    err=0.
    def charge(n,e1,e2,weight):
        # entries off by e in a density of n spins: trace norm off by at most 2^(n/2) * 2^n * e
        nonlocal err; k=2**(1.5*n); err+=weight*(k*e1+k*e2+k*k*e1*e2)*1.01
    # columns 1, 2: vertical bonds, and bonds from column 1 to 2
    pB,eB=ch.rdm([(0,B),(1,B),(2,B),(3,B),(1,b),(2,b)]); pT,eT=ch.rdm([(0,0),(1,0),(2,0),(3,0),(1,1),(2,1)])
    X=con('uvabcd,acmnkl->uvbdmnkl',gl,pB); X=con('uvbdmnkl,bdpqrs->uvmnklpqrs',X,pT); X=con('uvmnklpqrs,xympnq->uvxyklrs',X,gr)
    X=con('ABCDuvxy,uvxyklrs->ABCDklrs',Sf,X); X=con('abcdkABr,ABCDklrs->abcdCDls',S1,X); X=con('efghlCDs,abcdCDls->abcdefgh',S2,X)
    E=across(X)+sum(bond(X,c+i,c+i+1,v) for c in (0,4) for i in range(3)); charge(6,eB,eT,13*.75)
    # bonds from b down to row W-3 and from t up to row 2, columns 1 and 2
    mix=lambda c: sum(c[a]*OPS[a] for a in range(3))
    for x in (1,2):
        Sx,Fx=(S1,fr) if x==1 else (S2,fl); cut='f' if x==1 else 'e'; keep='e' if x==1 else 'f'
        near={}
        for side in 'BT':    # density of the edge spins and of the outside neighbour, for the two bonds of each b or t
            s=[(i,B if side=='B' else 0) for i in range(4)]+[(x,b if side=='B' else 1)]
            near[side]=[ch.rdm(s+[q]) for q in (((x,r),(x+1,r)) if side=='B' else ((x,2),(x-1,2)))]
        for c in range(3):
            for side in 'BT':
                (R1,e1),(R2,e2)=near[side]; at=lambda R,o: np.tensordot(R,o.reshape(4),(5,0))
                if side=='B':
                    Z=con('abcdef,'+cut+'->abcd'+keep,pT,tr); XB,XT=at(R1,mix(v[:,c]))+at(R2,mix(d[c,:])),Z
                else:
                    Z=con('abcdef,'+cut+'->abcd'+keep,pB,tr); XB,XT=Z,at(R1,mix(v[c,:]))+at(R2,mix(d[:,c]))
                e1,e2=1.5*e1,1.5*e2      # sum of |entries| of mix() is below 1.5
                X=con('uvabcd,acmnk->uvbdmnk',gl,XB); X=con('uvbdmnk,bdpqr->uvmnkpqr',X,XT); X=con('uvmnkpqr,xympnq->uvxykr',X,gr)
                X=con('ABuvxy,uvxykr->ABkr',Fx,X); Z=con('abcdkABr,ABkr->abcd',Sx,X)
                E+=float(con('abcd,a,b,c,d->',Z,*([O[c],tr,tr,tr] if side=='B' else [tr,tr,tr,O[c]])))
                charge(5,e1+e2,0.,.5); charge(6,0.,eT if side=='B' else eB,1.)
    # columns 2, 3: bonds from column 2 to 3
    pB,eB=ch.rdm([(i,B) for i in range(6)]+[(2,b),(3,b)]); pT,eT=ch.rdm([(i,0) for i in range(6)]+[(2,1),(3,1)])
    full=np.empty([4]*8)
    for k in range(4):
        for l in range(4):       # one slice of the legs k, l at a time, to save memory
            X=con('uvabcd,acmnef->uvbdmnef',gl,pB[...,k,l]); X=con('uvbdmnef,bdpqghrs->uvmnefpqghrs',X,pT); X=con('uvmnefpqghrs,xyegfh->uvmnpqxyrs',X,gr)
            X=con('ABCDmpnq,uvmnpqxyrs->ABCDuvxyrs',Sg,X); X=con('EFuvAB,ABCDuvxyrs->EFCDxyrs',fl,X); full[:,:,:,:,k,l]=con('GHCDxy,EFCDxyrs->EFGHrs',fr,X)
    X=con('abcdkEFr,EFGHklrs->abcdGHls',S2,full); X=con('efghlGHs,abcdGHls->abcdefgh',S1,X); E+=across(X); charge(8,eB,eT,7*.75)
    return E,err+1e-8       # 1e-8: rounding inside the gate contractions, see README
def certified_upper(AL,C,gates,bonds,log=print):
    ch=Channel(AL,C,log=log); W=ch.W; h,v,d=bonds; E,err=seam_energy(ch,gates,bonds,log); log(f'  seam: {E:.9f} for two columns, error {err:.1e}')
    for y in range(2,W-2):
        for q,M in [((1,y),h)]+([((0,y+1),v)] if y<W-3 else []):
            R,e=ch.rdm([(0,y),q]); E+=2*sum(M[a,c]*float(np.einsum('ij,i,j->',R,OPS[a].reshape(4),OPS[c].reshape(4))) for a in range(3) for c in range(3)); err+=2*.75*8*e*1.01
        if y<W-3:
            R,e=ch.rdm([(0,y+1),(1,y)]); E+=2*sum(d[a,c]*float(np.einsum('ij,i,j->',R,OPS[a].reshape(4),OPS[c].reshape(4))) for a in range(3) for c in range(3)); err+=2*.75*8*e*1.01
    blocks=14.8*math.sqrt(ch.drift)
    log(f'  energy per site {E/2/W:.9f}, arithmetic error {err/2/W:.1e}, finite blocks {blocks:.1e}')
    return E/2/W+err/2/W+blocks+1e-12
