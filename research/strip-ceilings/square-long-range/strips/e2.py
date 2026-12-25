"""Energy of strips joined by U1 (long range, inner) and one or two layers of 2x2 gates (outer): p0 on columns (0,1),(2,3),... , p1 outermost on (1,2),(3,4),..."""
from cone2 import *; import u1
from heff import project
PX,PJ,PZ=RE['X'],RE['J'],RE['Z']
def cone_rho(Rl,Ru,cp,n,flip=None):
    """like cone_density, in the Z basis; flip=(side, site k, delta): a spin off the edge row of that side is flipped too (phase with the cone sites of the other side)"""
    Bl,Bu=basis(n,True),basis(n,False); T=lambda R,B: B.T[None]@R.to(C128)@B.conj()[None]
    rl,ru=T(Rl,Bl),T(Ru,Bu); f=flips_index(n).reshape(-1); d=2**n; a=torch.tensor(list(itertools.product((1.,-1.),repeat=n))); v=lambda t: 0. if t is None else float(t)
    th=torch.tensor([[v(cp.theta(j-i,0,0)) for j in range(n)] for i in range(n)]); ph=torch.exp(1j*(a@th@a.T))
    x=rl[f].reshape(d,d,d,d).permute(2,0,3,1); y=ru[f].reshape(d,d,d,d).permute(0,2,1,3); M=x*y*ph[:,:,None,None]*ph.conj()[None,None]
    if flip is not None:
        side,(xk,ak),dl=flip
        if side=='l': w=torch.exp(1j*dl*(a@torch.tensor([v(cp.theta(j-xk,ak,0)) for j in range(n)]))); M=M*w[None,:,None,None]*w[None,None,None,:]
        else: w=torch.exp(1j*dl*(a@torch.tensor([v(cp.theta(xk-i,0,ak)) for i in range(n)]))); M=M*w[:,None,None,None]*w[None,None,:,None]
    # to the Z basis of all spins, M^T acts as the density matrix
    h=torch.tensor([[1,1],[1,-1]],dtype=C128)/math.sqrt(2); Hn=torch.ones(1,1,dtype=C128)
    for _ in range(n): Hn=torch.kron(Hn,h)
    Yn=basis(n,False); M=torch.einsum('abcd,sa->sbcd',M.permute(2,3,0,1),Hn); M=torch.einsum('sbcd,tb->stcd',M,Yn); M=torch.einsum('stcd,uc->stud',M,Hn.conj()); M=torch.einsum('stud,wd->stuw',M,Yn.conj())
    return M.reshape(d*d,d*d)
class Seam:
    """all densities one edge needs. layers = 1 (p0) or 2 (p0, p1)"""
    def __init__(S,D,edge,cp,layers):
        S.K=Cone(D,edge,cp); S.cp=cp; S.edge=edge; S.layers=layers; S.n=4 if layers==1 else 6; S.nv=2 if layers==1 else 4; S.xs=(0,1) if layers==1 else (1,2); S.req={}; S.calls=[]
        S.big=(S.ask(S.n,True),S.ask(S.n,False)); S.vert=[]
        for side in 'lu':
            low=side=='l'
            for x in S.xs:
                k=(x,1); s=s_(*k) if low else 1.
                # X, Y, Z of site k in the frame of |S>: lower X -> s Y, Y -> -s X, Z -> Z ; upper unchanged. Y_S = -i J (no flip), Z_S = T+ + T-, X_S = (T+ - T-)/i, T^t = (Z + i t X)/2
                diag=S.ask(S.nv,low,{k:('J',True)}); oth0=S.ask(S.nv,not low)
                fl=[]
                for t in (1,-1):
                    dl=s*t; fl.append((t,dl,S.ask(S.nv,low,{k:('Z',False)}),S.ask(S.nv,low,{k:('X',False)}),S.ask(S.nv,not low,None,{k:dl})))
                S.vert.append((side,x,s,diag,oth0,fl))
    def ask(S,n,lower,ins=None,extra=None):
        """handle of a density. Everything is taken from the upper strip with extra flips +1: the lower strip has the flips times the staggered sign, opposite flips give the transpose"""
        ins=tuple(sorted((ins or {}).items())); ex=[(k,int(v*(s_(*k) if lower else 1))) for k,v in (extra or {}).items()]; tr=bool(ex) and ex[0][1]<0; ex=tuple((k,abs(v)) for k,v in ex); key=(n,False,ins,ex)
        if key not in S.req: S.req[key]=len(S.calls); S.calls.append(key)
        sg=torch.tensor([s_(k,0) if lower else 1. for k in range(n)])*(-1. if tr else 1.); ix=((pats(n)*sg+1)*3**torch.arange(n-1,-1,-1)).sum(1).long(); return S.req[key],ix,tr
    @staticmethod
    def get(R,h): v=R[h[0]][h[1]]; return v.transpose(1,2) if h[2] else v
    def densities(S):
        out=[]
        for n,lower,ins,extra in S.calls: out.append(S.K.dens(n,lower,{k:(RE[o],rot) for k,(o,rot) in ins},dict(extra)))
        return out
    def rhos(S,R):
        """density of the big cone, and densities with X, Y, Z of one spin of the second row"""
        G=lambda h: S.get(R,h); big=cone_rho(G(S.big[0]),G(S.big[1]),S.cp,S.n).real; v=[]
        for side,x,s,diag,oth,fl in S.vert:
            low=side=='l'; pr=lambda a,b,**k: cone_rho(a,b,S.cp,S.nv,**k) if low else cone_rho(b,a,S.cp,S.nv,**k)
            ydiag=-1j*pr(G(diag),G(oth)); Z=0.; X=0.
            for t,dl,iz,ix,o in fl:
                p=pr((G(iz)+1j*t*G(ix))/2,G(o).to(C128),flip=(side,(x,1),dl)); Z=Z+p; X=X+p*(t/1j)
            if low: rx,ry,rz=s*ydiag,-s*X,Z
            else: rx,ry,rz=X,ydiag,Z
            v.append((side,x,rx,ry,rz))
        return big,v
def apply2(g,rho,q,N):
    """g rho g^+ on qubits q"""
    k=len(q); t=rho.reshape([2]*(2*N)); g2=g.reshape([2]*(2*k)); 
    t=torch.tensordot(g2,t,dims=(list(range(k,2*k)),q)); rest=[i for i in range(2*N) if i not in q]; t=t.permute([ (list(q)+rest).index(i) for i in range(2*N)])
    qq=[N+i for i in q]; t=torch.tensordot(g2.conj(),t,dims=(list(range(k,2*k)),qq)); rest=[i for i in range(2*N) if i not in qq]; return t.permute([(qq+rest).index(i) for i in range(2*N)])
def reduce_(rho,N,keep):
    t=rho.reshape([2]*(2*N)); let=list(range(2*N))
    for i in range(N):
        if i not in keep: let[N+i]=let[i]
    out=[let[i] for i in keep]+[let[N+i] for i in keep]; d=2**len(keep); return torch.einsum(t,let,out).reshape(d,d)
def two(rho,N,i,j): return reduce_(rho,N,[i,j])
HB=bond(2,0,1,-1.,1.,-1.).real
_E=None
def gens():
    global _E
    if _E is None:
        G=[]
        for s in itertools.product('IXJZ',repeat=4):
            if s.count('J')%2==1 and (s.count('J')+s.count('X'))%2==0: G.append(kron(*[RE[c] for c in s]))
        _E=torch.stack(G)
    return _E
def gate(v): return torch.matrix_exp(torch.einsum('a,abc->bc',v,gens()))
def seam_energy(big,vert,gs,parts=None):
    """energy of everything the gates of one seam touch, both strips, per two columns"""
    c={'x':-.25,'y':.25,'z':-.25}; P={'x':PX,'y':P_Y,'z':PZ}
    if len(gs)==1:
        g=gs[0]; n=4; N=8; q=lambda x:[x,x+1,n+x,n+x+1]; r=apply2(g,apply2(g,big,q(0),N),q(2),N); e=(two(r,N,0,4)*HB).sum()+(two(r,N,1,5)*HB).sum(); h0=(two(r,N,0,1)*HB).sum()+(two(r,N,4,5)*HB).sum(); h1=(two(r,N,1,2)*HB).sum()+(two(r,N,5,6)*HB).sum(); nv=2; qv=[[0,1,2,3]]; gv=[g]
    else:
        g,k=gs; N=12; n=6; q=lambda x:[x,x+1,n+x,n+x+1]; r=big
        r=reduce_(apply2(g,r,q(0),12),12,[1,2,3,4,5,7,8,9,10,11]); r=reduce_(apply2(g,r,[3,4,8,9],10),10,[0,1,2,3,5,6,7,8])      # columns 1..4
        r=apply2(g,r,[1,2,5,6],8); r=apply2(k,apply2(k,r,[0,1,4,5],8),[2,3,6,7],8); N=8
        e=(two(r,N,0,4)*HB).sum()+(two(r,N,1,5)*HB).sum(); h0=(two(r,N,0,1)*HB).sum()+(two(r,N,4,5)*HB).sum(); h1=(two(r,N,1,2)*HB).sum()+(two(r,N,5,6)*HB).sum(); nv=4; qv=[[0,1,4,5],[2,3,6,7],[1,2,5,6]]; gv=[g,g,k]
    ev=0.
    for side,x,rx,ry,rz in vert:
        i=x if side=='l' else nv+x
        for o,rho in (('x',rx),('y',ry),('z',rz)):
            t=rho
            for gg,qq in zip(gv,qv): t=apply2(gg.to(C128),t,qq,2*nv)
            ev=ev+c[o]*torch.trace(reduce_(t,2*nv,[i])@P[o].to(C128)).real
    if parts is not None: parts.update(seam=float(e.detach()),hor_in=float(h0.detach()),hor_out=float(h1.detach()),ver=float(ev.detach() if torch.is_tensor(ev) else ev))
    return e+h0+h1+ev
P_Y=P['Y']
class Full:
    def __init__(S,D,cps,layers):
        S.D=D; S.H=D.H; S.J=Joined(D); S.cps=cps; S.layers=layers; S.seams={e:Seam(D,e,cps[e],layers) for e in 'tb'}; S.R={e:S.seams[e].densities() for e in 'tb'}; S.strings()
        with torch.no_grad(): S.rho={e:S.seams[e].rhos(S.R[e]) for e in 'tb'}
        for e in 'tb': b,v=S.rho[e]; S.rho[e]=(b.real,v)
    def strings(S):
        """factors of the double flips of in-strip bonds off the edge rows"""
        J=S.J; H=S.H; S.f={}; S.frec=[]
        for e in 'tb':
            cp=S.cps[e]; ex=[]
            for (i,j) in J.bonds:
                k=[(x,H-1-y if e=='t' else y) for x,y in (i,j)]
                if min(k[0][1],k[1][1])==0 or min(k[0][1],k[1][1])>=cp.r: continue
                ex.append(((i,j),((),tuple(zip(k,(1,-1))))))
            if not ex: continue
            M,fac=matrices([q for _,q in ex],cp,H,e,S.D.R.dtype); v=S.D.expect(M).double()
            for (b,q),x in zip(ex,v): S.f.setdefault(b,{})[e]=x; S.frec.append((e,b,q))
    def rest(S,f=None,loc=None):
        J=S.J; H=S.H; E=0.; f=S.f if f is None else f; loc=J.loc if loc is None else loc
        for (i,j) in J.bonds:
            if 0 in (i[1],j[1]) or H-1 in (i[1],j[1]): continue
            x,y,z=loc[i,j]; w=1.
            for v in f.get((i,j),{}).values(): w=w*v
            E=E+(-(x+z)*w+y)/4
        return E
    def energy(S,gs,parts=None):
        """gs: {'t': [vectors], 'b': [vectors]}: energy per site"""
        E=S.rest()
        for e in 'tb': p={}; E=E+seam_energy(*S.rho[e],[gate(v) for v in gs[e]],p)/4; parts is not None and parts.update({e:p})
        return E/S.H
    def optimise(S,gs,it=30):
        out={}
        for e in 'tb':
            x=torch.stack(gs[e]).clone().requires_grad_(True); opt=torch.optim.LBFGS([x],max_iter=it,max_eval=int(1.3*it)+2,history_size=20,line_search_fn='strong_wolfe',tolerance_grad=1e-8,tolerance_change=1e-11)
            def fn(): opt.zero_grad(); l=seam_energy(*S.rho[e],[gate(v) for v in x]); l.backward(); return l
            opt.step(fn); out[e]=[v.detach() for v in x]
        return out
