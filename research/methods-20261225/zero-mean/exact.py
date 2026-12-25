"""Zero-variance controls on small lattices, by full enumeration (no sampling).
C_g(x) = sum_y H_xy psi(y)/psi(x) (g(y)-g(x)) has mean 0 under psi^2. How much of Var(E_L) do free g's remove?"""
import itertools, numpy as np, scipy.sparse as sp, scipy.sparse.linalg as sla
def bonds(Lx,Ly,vecs,per):
    out=set()
    for x in range(Lx):
        for y in range(Ly):
            for dx,dy in vecs:
                X,Y=x+dx,y+dy
                if per: X%=Lx;Y%=Ly
                if 0<=X<Lx and 0<=Y<Ly and (X,Y)!=(x,y): out.add(tuple(sorted((x*Ly+y,X*Ly+Y))))
    return sorted(out)
def spin(Lx,Ly,J2,per=True):
    N=Lx*Ly; nn=bonds(Lx,Ly,[(1,0),(0,1)],per); nnn=bonds(Lx,Ly,[(1,1),(1,-1)],per)
    st=np.array([sum(1<<i for i in c) for c in itertools.combinations(range(N),N//2)]); st.sort()
    s=((st[:,None]>>np.arange(N))&1)*2-1
    r,c,v=[],[],[]; diag=np.zeros(len(st))
    for J,bs in((1.,nn),(J2,nnn)):
        for i,j in bs:
            zz=s[:,i]*s[:,j]; diag+=J*zz/4
            f=np.nonzero(zz<0)[0]; r+=[f]; c+=[np.searchsorted(st,st[f]^((1<<i)|(1<<j)))]; v+=[np.full(len(f),J/2)]
    H=sp.csr_matrix((np.concatenate(v),(np.concatenate(r),np.concatenate(c))),(len(st),)*2)
    zz1=sum(s[:,i]*s[:,j] for i,j in nn); zz2=sum(s[:,i]*s[:,j] for i,j in nnn)
    sub=np.array([(-1)**(i//Ly+i%Ly) for i in range(N)])
    A=(((1-s)//2)*(sub>0)).sum(1); marshall=(-1.)**A
    dist=np.array([[min((a//Ly-b//Ly)%Lx,(b//Ly-a//Ly)%Lx)**2+min((a%Ly-b%Ly)%Ly,(b%Ly-a%Ly)%Ly)**2 for b in range(N)] for a in range(N)])
    corr={d:np.einsum('ni,ij,nj->n',s,(dist==d)*1.,s)/2 for d in np.unique(dist)[1:]}
    return N,H+sp.diags(diag),dict(zz1=zz1,zz2=zz2),corr,marshall
def hubbard(Lx,Ly,U,nu,nd,per=True):
    N=Lx*Ly; nn=bonds(Lx,Ly,[(1,0),(0,1)],per)
    def one(n):
        st=[c for c in itertools.combinations(range(N),n)]; ix={c:k for k,c in enumerate(st)}; r,c,v=[],[],[]
        for k,o in enumerate(st):
            for i,j in nn:
                for a,b in((i,j),(j,i)):
                    if a in o and b not in o:
                        l=list(o); p=l.index(a); l.pop(p); q=sum(x<b for x in l); l.insert(q,b)
                        r.append(ix[tuple(l)]);c.append(k);v.append(-(-1.)**(p+q))
        occ=np.zeros((len(st),N)); 
        for k,o in enumerate(st): occ[k,list(o)]=1
        return st,sp.csr_matrix((v,(r,c)),(len(st),)*2),occ
    su,Tu,ou=one(nu); sd,Td,od=one(nd)
    H=sp.kron(Tu,sp.eye(len(sd)))+sp.kron(sp.eye(len(su)),Td)
    n1=np.repeat(ou,len(sd),0); n2=np.tile(od,(len(su),1)); D=(n1*n2).sum(1); n=n1+n2; m=n1-n2
    h1=np.zeros((N,N)); 
    for i,j in nn: h1[i,j]=h1[j,i]=-1
    h1+=1e-3*np.diag(np.random.default_rng(0).normal(size=N))
    w,V=np.linalg.eigh(h1)
    du=np.array([np.linalg.det(V[list(o)][:,:nu]) for o in su]); dd=np.array([np.linalg.det(V[list(o)][:,:nd]) for o in sd])
    nnc=sum(n[:,i]*n[:,j] for i,j in nn); mmc=sum(m[:,i]*m[:,j] for i,j in nn)
    return N,(H+sp.diags(U*D)).tocsr(),dict(D=D,nn=nnc,mm=mmc),dict(D=D,nn=nnc,mm=mmc),np.kron(du,dd)
def analyse(name,N,H,free,feats,base):
    E0=sla.eigsh(H,k=1,which='SA')[0][0]
    F=np.stack([f-f.mean() for f in feats.values()],1).astype(float); lam=np.zeros(F.shape[1])
    ok=np.abs(base)>1e-12
    from scipy.optimize import minimize
    def en(l):
        p=base*np.exp(np.clip(F@l,-60,60)); p/=np.linalg.norm(p); return p@(H@p)
    for tag in('unoptimised','optimised'):
        if tag=='optimised': lam=minimize(en,lam,method='BFGS').x
        p=base*np.exp(F@lam); p/=np.linalg.norm(p); p=np.where(np.abs(p)>1e-14,p,0)
        s=p!=0; Hs=H[s][:,s]; q=p[s]; w=q*q; EL=(Hs@q)/q; E=w@EL
        # energy with full support is the same as with s only
        cols={'log|psi|':np.log(np.abs(q))}|{k:v[s].astype(float) for k,v in free.items()}
        C=np.stack([(Hs@(q*g))/q-g*EL for g in cols.values()],1)
        var=w@(EL-E)**2
        def red(ix):
            A=C[:,ix]*np.sqrt(w)[:,None]; b=(EL-E)*np.sqrt(w); c=np.linalg.lstsq(A,b,rcond=None)[0]; return (var/((b-A@c)@(b-A@c))),c
        r,c=red(list(range(C.shape[1])))
        # energy of psi*(1-c.g): the variance fit used as a wavefunction change, and exp form
        g=np.stack(list(cols.values()),1); g=g-w@g; u=-g@c
        pe=q*np.exp(u); pe/=np.linalg.norm(pe); Ee=pe@(Hs@pe)
        # best first-order (Ritz) change in the same span
        B=np.concatenate([q[:,None],q[:,None]*g],1); import scipy.linalg as la
        S=B.T@B; Hm=B.T@(Hs@B); Er=la.eigh(Hm,S+1e-12*np.eye(len(S))*np.trace(S))[0][0]
        print(f"{name:26s}{tag:12s} E/N {E/N:.5f} gap {1e3*(E-E0)/N:7.2f}e-3 sd/N {np.sqrt(var)/N:.4f} mean(C) {np.abs(w@C).max():.0e} var/ each {' '.join('%.2f'%red([i])[0] for i in range(C.shape[1]))} all {r:.2f} | gap left: exp(fit) {(Ee-E0)/(E-E0):.2f} ritz {(Er-E0)/(E-E0):.2f}")
if __name__=='__main__':
    for J2 in(0.,.5): N,H,f,c,b=spin(4,4,J2); analyse(f'J1J2 4x4 J2={J2}',N,H,f,c,b)
    N,H,f,c,b=spin(4,3,.5,False); analyse('J1J2 4x3 open',N,H,f,c,b)
    for U in(4,8): N,H,f,c,b=hubbard(3,3,U,4,4); analyse(f'Hubbard 3x3 U={U} 4+4',N,H,f,c,b)
    N,H,f,c,b=hubbard(4,2,8,3,3,False); analyse('Hubbard 4x2 open 3+3',N,H,f,c,b)
