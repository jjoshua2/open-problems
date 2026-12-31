"""The 8x8 Hubbard proof program against separate code: a random strip state of the entry's form (28 electrons, total spin zero, half turn, few multiplets) and the entry's own gates.
Own code: occupation-number states with explicit electron signs, the full strip of 32 sites, every term of the Hamiltonian on the torus from its definition, each with the gates it sees.
python whole.py SEED [run.py] (135 s on four cores)"""
import os,sys,time,math,types; os.environ.setdefault('OPENBLAS_NUM_THREADS','4')
import numpy as np
t0=time.time(); say=lambda *a: print(f'{time.time()-t0:6.1f}s',*a,flush=True); seed=int(sys.argv[1]); path=sys.argv[2] if len(sys.argv)>2 else os.path.join(os.path.dirname(os.path.abspath(__file__)),'..','..','hubbard-8x8','run.py')
m=types.ModuleType('prog'); s=open(path).read().rstrip(); tail="if __name__=='__main__': main()"; assert s.endswith(tail); exec(compile(s[:-len(tail)],path,'exec'),m.__dict__)
W,NE=8,28; n=2*W; assert m.W==W and m.ELECTRONS==NE; rng=np.random.default_rng(seed); U_=8.
# ---- a random strip: tensors of rows zero and one between sectors (electrons, doubled spin), and the matrix C in the middle
def after(l): N,J=l; return [(N,J),(N+2,J)]+[(N+1,j) for j in (J-1,J+1) if j>=0]
dims=[{(0,0):1}]; A=[]
for k in range(1,n+1):
    rows={}
    for l,c in dims[-1].items():
        for r in after(l):
            if abs(r[0]-k*NE/(2*n))<=2.1 and r[1]<=2: rows[r]=rows.get(r,0)+c
    d={r:min(2,c) for r,c in rows.items()}; a={}
    for r,c in d.items():
        ls=[l for l in dims[-1] if r in after(l)]; M=np.linalg.qr(rng.standard_normal((sum(dims[-1][l] for l in ls),c)))[0]; i=0
        for l in ls: a[l,r]=M[i:i+dims[-1][l]]; i+=dims[-1][l]
    dims.append(d); A.append(a)
C={r:rng.standard_normal((c,dims[-1][NE-r[0],r[1]])) for r,c in dims[-1].items() if (NE-r[0],r[1]) in dims[-1]}
P=m.Proof(A,C,NE,say); th=m.unpack()[0]; gates=[m.gate(x) for x in th]; er,dr=P.rows(); es,ds,_=m.seam_energy(gates,P); say('program: rows one and two %.13f, seam %.13f, per site %.14f, error at most %.1e'%(er,es,(er+es)/32,(dr+ds)/32)); gates=[m.orthogonal(g)[0].a for g in gates]
# ---- own code. A site is 0 empty, 1 up, 2 down, 3 = c+_up c+_down |empty>; electrons are ordered site after site, up before down
def cg_half(j,mm,sz,K,M):
    if mm+sz!=M or abs(mm)>j or abs(M)>K: return 0.
    p,q=(j+M+1)/2/(j+1),(j-M+1)/2/(j+1); return (math.sqrt(p) if sz==1 else math.sqrt(q)) if K==j+1 else (-math.sqrt(q) if sz==1 else math.sqrt(p))
states=lambda d: [(r,a,mm) for r in sorted(d) for a in range(d[r]) for mm in range(-r[1],r[1]+1,2)]; ne=np.array([0,1,1,2]); par=ne%2
def dense(a,dl,dr):
    L,R=states(dl),states(dr); B=np.zeros((4,len(L),len(R)))
    for i,(l,x,ml) in enumerate(L):
        for j,(r,y,mr) in enumerate(R):
            if (l,r) not in a: continue
            v=a[l,r][x,y]
            if r[0]==l[0]+1: 
                if abs(mr-ml)==1: B[1 if mr>ml else 2,i,j]=v*cg_half(l[1],ml,mr-ml,r[1],mr)
            elif ml==mr: B[0 if r[0]==l[0] else 3,i,j]=v
    return B
low=[dense(P.A[k],P.dim[k],P.dim[k+1]) for k in range(n)]; mid=states(P.dim[n]); K0=np.zeros((len(mid),)*2)
for i,(r,a,x) in enumerate(mid):
    for j,(q,b,y) in enumerate(mid):
        if q==(NE-r[0],r[1]) and y==-x and r in P.C: K0[i,j]=P.C[r][a,b]*(-1)**((r[1]-x)//2)/math.sqrt(r[1]+1)          # <J x, J -x | 0 0>
# half turn: site k of the lower rows becomes site 31-k; putting the electrons back into the order of the sites gives (-1)^(n_l N_l), N_l electrons before site l
turned=[low[k]*np.where((par[:,None]*np.array([l[0]%2 for l,_,_ in states(P.dim[k])]))%2==1,-1.,1.)[:,:,None] for k in range(n)]
site=low[:-1]+[np.einsum('sij,jk->sik',low[-1],K0)]+[B.transpose(0,2,1) for B in turned[::-1]]          # 32 tensors [state, left, right]
def half(sites,right):
    """environment of the open sites from one end: [2 bra/ket digits..., bond, bond], parity of the change on the open sites"""
    order=range(len(site)-1,-1,-1) if right else range(len(site)); E=np.ones((1,1,1)); odd=np.zeros(1,int); stop=sites[0] if right else sites[-1]
    for k in order:
        B=site[k].transpose(0,2,1) if right else site[k]
        X=[np.einsum('pij,il->plj',E,B[t],optimize=True) for t in range(4)]
        if k in sites:
            E=np.concatenate([X[t]@B[u] for t in range(4) for u in range(4)]); o=np.concatenate([odd^(par[t]^par[u]) for t in range(4) for u in range(4)]); q=len(odd); w=int(round(math.log(q,16))); E=E.reshape((16,q)+E.shape[1:]); E=(E if right else E.swapaxes(0,1)).reshape((-1,)+E.shape[2:]); o=o.reshape(16,q); odd=(o if right else o.T).reshape(-1)
        else: E=sum(X[t]@B[t]*np.where(odd*par[t]==1,-1.,1.)[:,None,None] for t in range(4))          # the Jordan-Wigner string of the open sites
        if k==stop: return E,odd
def dens(sites):
    if not sites: return np.ones((1,1))
    # [ket;bra] on some sites of the strip, such that sum rho * O is the expectation value of every even operator O written with the electrons of these sites alone
    sites=sorted(sites); c=len(sites)//2; k=len(sites)
    if c==0: L=(np.ones((1,1,1)),np.zeros(1,int)); first=-1
    else: L=half(sites[:c],False); first=sites[c-1]
    R=half(sites[c:],True); E,odd=L
    for q in range(first+1,sites[c]): B=site[q]; E=sum(np.einsum('pij,il->plj',E,B[t],optimize=True)@B[t]*np.where(odd*par[t]==1,-1.,1.)[:,None,None] for t in range(4))
    M=E.reshape(len(E),-1)@R[0].reshape(len(R[0]),-1).T; M=np.where(odd[:,None]==R[1],M,0.); return M.reshape([4]*(2*k)).transpose([2*i for i in range(k)]+[2*i+1 for i in range(k)]).reshape(4**k,-1)
def digits(x,k): return np.array([x//4**(k-1-i)%4 for i in range(k)])
def hop(idx,k,i,j):
    """- sum over spin of c+_i c_j + c+_j c_i on the listed states of k sites (a sector), as a matrix"""
    pos={int(x):q for q,x in enumerate(idx)}; H=np.zeros((len(idx),)*2); lo=lambda st,mode: sum(st[:mode])%2
    for q,x in enumerate(idx):
        st=[b for v in digits(int(x),k) for b in (int(v)&1,int(v)>>1)]
        for sp in (0,1):
            for a,b in ((2*i+sp,2*j+sp),(2*j+sp,2*i+sp)):
                if st[b]!=1 or st[a]!=0: continue
                z=list(st); g=(-1)**lo(z,b); z[b]=0; g*=(-1)**lo(z,a); z[a]=1; y=0
                for u in range(k): y=4*y+z[2*u]+2*z[2*u+1]
                H[pos[y],q]-=g
    return H
def embed(G,w,D):
    """matrix of the even operator G of the sites w (positions, ascending) between the states with the digits D[site, state]"""
    k=len(D); rest=[i for i in range(k) if i not in w]; sub=sum(D[i]*4**(len(w)-1-z) for z,i in enumerate(w)); oth=sum((D[i]*4**z for z,i in enumerate(rest)),np.zeros(D.shape[1],int)); p=par[D]; g=np.where(sum((p[u]*p[v] for u in rest for v in w if u<v),np.zeros(D.shape[1],int))%2==1,-1.,1.)
    return G[sub[:,None],sub]*(oth[:,None]==oth)*(g[:,None]*g)
def cluster(ka,kb,used,terms):
    """expectation values, after the gates `used` = [(gate, positions)], of terms ('hop',i,j) or ('U',i) on the sites ka of row three (and two) of A and kb of B"""
    k=len(ka)+len(kb); RA,RB=dens(ka),dens(kb); D=digits(np.arange(4**k),k); up,dn=(D&1).sum(0),(D>>1).sum(0); out=np.zeros(len(terms)); trace=0.
    for a in range(k+1):
        for b in range(k+1):
            idx=np.flatnonzero((up==a)&(dn==b)); ia,ib=idx//4**len(kb),idx%4**len(kb); r=RA[ia[:,None],ia]*RB[ib[:,None],ib]; trace+=np.trace(r); d=D[:,idx]
            for G,w in used: g=embed(G,w,d); r=g@r@g.T
            for z,t in enumerate(terms):
                if t[0]=='U': out[z]+=U_*float(np.diag(r)[d[t[1]]==3].sum())
                else: out[z]+=float(np.vdot(hop(idx,k,t[1],t[2]),r)) if len(idx)<300 else fast_hop(idx,d,k,t[1],t[2],r)
    assert abs(trace-1)<1e-10,trace; return out
def fast_hop(idx,d,k,i,j,r):
    """the same expectation value without building the matrix"""
    tot=0.; look=np.full(4**k,-1); look[idx]=np.arange(len(idx)); bits=np.array([(d[u]>>v)&1 for u in range(k) for v in (0,1)]); before=np.concatenate([np.zeros((1,len(idx)),int),np.cumsum(bits,0)])
    for sp in (0,1):
        for a,b in ((2*i+sp,2*j+sp),(2*j+sp,2*i+sp)):
            q=np.flatnonzero((bits[b]==1)&(bits[a]==0)); g=before[b,q]+before[a,q]-(1 if b<a else 0); y=idx[q]+(1+sp)*(4**(k-1-a//2)-4**(k-1-b//2)); tot-=float((np.where(g%2==1,-1.,1.)*r[look[y],q]).sum())
    return tot
nrm=np.ones((1,1))
for B in site: nrm=sum(b.T@nrm@b for b in B)
say('own strip: norm minus one %.1e, states on the middle bond %d'%(nrm[0,0]-1,len(mid))); r=dens([3,12]); D2=digits(np.arange(16),2); assert abs(np.vdot(hop(np.arange(16),2,0,1),r)-fast_hop(np.arange(16),D2,2,0,1,r))<1e-13
# ---- the torus: rows 0..7, strip rows 0-3 and 4-7. One seam (A above row 3, B row 0) and one strip's inner rows; the other half of the torus is a copy
tot={}; count=0; groups={}
for y in range(4):
    for x in range(W):
        for t in (('U',(x,y)),('hop',(x,y),((x+1)%W,y)),('hop',(x,y),(x,y+1))):          # rows 0..3 belong to A here; row 4 is row zero of B
            count+=1; st=t[1:]
            if y==0 and all(q[1]==0 for q in st): st=[(q[0],4) for q in st]          # terms inside row zero: the same as in row zero of B
            elif y==0: st=[(q[0],q[1]+4) for q in st]                                 # row zero to row one: in B
            used=sorted({q[0]//2 for q in st if q[1] in (3,4)}); K=sorted({(x2,y2) for p in used for x2 in (2*p,2*p+1) for y2 in (3,4)}|set(st),key=lambda q:(q[1],q[0])); groups.setdefault((tuple(used),tuple(K)),[]).append((t[0],st))
assert count==96
for (used,K),l in sorted(groups.items(),key=lambda z:len(z[0][1])):
    ka=[W*y+x for x,y in K if y<4]; kb=[W*(y-4)+x for x,y in K if y>=4]; at={q:i for i,q in enumerate(K)}; g=[(gates[p],[at[q] for q in ((2*p,3),(2*p+1,3),(2*p,4),(2*p+1,4))]) for p in used]
    v=cluster(ka,kb,g,[(a,*[at[q] for q in q_]) for a,q_ in l]); name='rows one and two' if not used else 'seam'; tot[name]=tot.get(name,0.)+float(v.sum())
    if len(K)>5: say('gates',used,len(K),'sites',len(l),'terms: %.13f'%v.sum())
say('own code: rows one and two %.13f, seam %.13f, per site %.14f'%(tot['rows one and two'],tot['seam'],sum(tot.values())/32)); assert abs(tot['rows one and two']-er)<1e-10 and abs(tot['seam']-es)<1e-10; print('they agree')
