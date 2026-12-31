"""self-consistent loop: gates, strip, (couplings)"""
from e2 import *; import argparse
RB={'I':RE['I'],'X':RE['X'],'J':RE['J'],'Z':RE['Z']}
_B={}
def paulis(n):
    if n not in _B:
        nm=[''.join(s) for s in itertools.product('IXJZ',repeat=n)]; M=torch.ones(1,1,1)
        for _ in range(n): B=torch.stack([RB[c] for c in 'IXJZ']); M=torch.einsum('aij,bkl->abikjl',M,B).reshape(-1,M.shape[1]*2,M.shape[2]*2)
        _B[n]=(nm,M)
    return _B[n]
def pauli_coeff(G,n):
    """G (P,2^n,2^n) -> (4^n, P): coefficients in the real basis I, X, J, Z"""
    P=len(G); t=G.reshape([P]+[2]*(2*n)); B=torch.stack([RB[c] for c in 'IXJZ'])/2
    for k in range(n): t=torch.tensordot(t,B,dims=([1,1+n-k],[1,2]))      # contracts s_k, s'_k ; appends the letter
    return t.reshape(P,-1).T
def collect(out,K,call,G,H,scale,small=1e-5):
    """operator sum_P G[P] x string(P) as strings of the strip Hamiltonian (up to two rotations outside the cone)"""
    n,lower,ins,extra=call; P=pats(n); R,r=K.R,K.r; ins=dict(ins); extra=dict(extra); sites=[]; al=[]
    for x in range(-R,n+R):
        for a in range(r):
            if a==0 and 0<=x<n: continue
            y=a if K.edge=='b' else H-1-a
            if (x,a) in ins and not ins[x,a][1]: continue
            t=K.rot(x,y,0,n,P,lower,extra)
            if t is not None: sites.append((x,a)); al.append(t)
    phys=lambda s:(s[0],s[1] if K.edge=='b' else H-1-s[1]); C=pauli_coeff(G,n)*scale; nm=paulis(n)[0]
    if al: al=torch.stack(al); w=torch.cos(al).prod(0); T=torch.tan(al)
    else: w=torch.ones(3**n); T=torch.zeros(0,3**n)
    base={}; extra_site=None
    for s,(o,rot) in ins.items(): base[phys(s)]=o; extra_site=s
    if ins and extra_site in sites: i=sites.index(extra_site); keepi=[q for q in range(len(sites)) if q!=i]; T=T[keepi]; sites=[sites[q] for q in keepi]      # J times its own rotation: cos J - sin; keep the first
    CW=C*w[None]; c0=CW.sum(1); c1=CW@T.T; c2=torch.einsum('bp,ip,jp->bij',CW,T,T) if len(sites) else None
    oddins=sum(o!='Z' for o in base.values())%2
    for b in range(len(nm)):
        if float(CW[b].abs().sum())<small: continue
        ops={**{phys((x,0)):c for x,c in enumerate(nm[b]) if c!='I'},**base}; odd=sum(c!='Z' for c in ops.values())%2
        if not odd:
            if abs(c0[b])>small: project(ops,H,out,float(c0[b]))
            for i in range(len(sites)):
                for j in range(i): 
                    v=float(c2[b,i,j])
                    if abs(v)>small: project({**ops,phys(sites[i]):'J',phys(sites[j]):'J'},H,out,v)
        else:
            for i in range(len(sites)):
                v=float(c1[b,i])
                if abs(v)>small: project({**ops,phys(sites[i]):'J'},H,out,v)
def heff2(F,gs,keep=1e-3,maxops=80):
    H=F.H; out={}; E=0.; leaves=[]; where=[]
    for e in 'tb':
        S=F.seams[e]; R=[z.clone().requires_grad_(True) for z in F.R[e]]; big,v=S.rhos(R); E_=seam_energy(big.real,v,[gate(q) for q in gs[e]])/4; g=torch.autograd.grad(E_,R,allow_unused=True); E+=float(E_.detach())
        for call,G in zip(S.calls,g):
            if G is not None: collect(out,S.K,call,G.detach(),H,1.)
        del big,v,E_,g
    loc={b:torch.tensor(F.J.loc[b],requires_grad=True) for b in F.J.bonds}; f={b:{e:x.clone().requires_grad_(True) for e,x in d.items()} for b,d in F.f.items()}; fl=[(b,e) for b in f for e in f[b]]
    Er=F.rest(f,loc); g=torch.autograd.grad(Er,list(loc.values())+[f[b][e] for b,e in fl],allow_unused=True); E+=float(Er.detach())
    for b,gl in zip(loc,g):
        if gl is None: continue
        i,j=b
        for c,l,s in zip(gl.tolist(),'XJZ',(1,-1,1)):
            if abs(c)>1e-12: project({i:l,j:l},H,out,c*s)
    from heff import expand
    q={(b,e):req for e,b,req in F.frec}
    for (b,e),c in zip(fl,g[len(loc):]):
        cp=F.cps[e]; ang={}
        for x in range(-cp.R,cp.R+2):
            for a in range(cp.r):
                t=angles(cp,q[b,e][1],(x,a))
                if not isinstance(t,float) and abs(float(t))>0: ang[(x,H-1-a if e=='t' else a)]=float(t)
        expand({},ang,H,out,float(c),order=2)
    items=sorted(out.items(),key=lambda q:-abs(q[1])); sel=[(k,c) for k,c in items if abs(c)>keep][:maxops]
    return [[k[0],[tuple(z) for z in k[1]],float(c)] for k,c in sel],items,E/H
if __name__=='__main__':
    a=argparse.ArgumentParser(); a.add_argument('start'); a.add_argument('D',type=int); a.add_argument('n',type=int); a.add_argument('out'); a.add_argument('--layers',type=int); a.add_argument('--keep',type=float,default=1e-3); a.add_argument('--ops',type=int,default=80); a.add_argument('--sweeps',type=int,default=4); a.add_argument('--it',type=int,default=20); a.add_argument('--th',type=int,default=1); a.add_argument('--time',type=float,default=110); a.add_argument('--skip',type=int,default=0); a.add_argument('--f4',type=int,default=1); a=a.parse_args(); torch.set_num_threads(a.th); T0=time.time()
    S,cps,gs,lay=pickle.load(open(a.start,'rb')); best=0; DT=torch.float32 if a.f4 else torch.float64; D=Dense(S,DT)
    if a.layers and a.layers>lay: gs={k:[v[0],.003*torch.randn(56,generator=torch.Generator().manual_seed(1))] for k,v in gs.items()}; lay=a.layers
    F=Full(D,cps,lay); e0=float(F.energy(gs)); print('start %.6f'%e0,f'{time.time()-T0:.0f}s',flush=True); tl=0
    for it in range(a.n):
        t1=time.time(); gs=F.optimise(gs,a.it) if it>=a.skip else gs; e1=float(F.energy(gs)); t2=time.time()
        if e1<best: best=e1; pickle.dump((S,cps,gs,lay),open(a.out,'wb'))
        if time.time()-T0+tl>a.time: print('gates %.6f'%e1); break
        sel,items,_=heff2(F,gs,a.keep,a.ops); t3=time.time(); S=u1.optimise(F.H,sel,[(a.D,a.sweeps)],log=lambda *q:0,S=S); t4=time.time(); D=Dense(S,DT); F=Full(D,cps,lay); e2=float(F.energy(gs)); tl=time.time()-t1
        print(it,'gates %.6f strip %.6f'%(e1,e2),'couplings',len(sel),'D',D.A[0].shape[1],f'gates {t2-t1:.0f} heff {t3-t2:.0f} strip {t4-t3:.0f} dens {time.time()-t4:.0f} t={time.time()-T0:.0f}',flush=True)
        if e2<best: best=e2; pickle.dump((S,cps,gs,lay),open(a.out,'wb'))
    print('best %.6f'%best)
