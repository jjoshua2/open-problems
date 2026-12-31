"""rounds of: field of the seam (both layers) -> new strip state -> new gates.  qgloop.py state.pkl gates.pt H m out g rounds seconds tol threads [ftol] [sweeps]"""
import sys,time,copy; LA=sys.argv[1:]; sys.argv=['x']; import qgopt; from qgopt import *; from mfloop import setfield; from squeeze import squeeze; ARG=LA
f,gp,H,M_,OUT,g,NR,SEC,TOL,TH=ARG[0],ARG[1],int(ARG[2]),int(ARG[3]),ARG[4],float(ARG[5]),int(ARG[6]),float(ARG[7]),float(ARG[8]),int(ARG[9]); FT=float(ARG[10]) if len(ARG)>10 else 3e-3; SW=int(ARG[11]) if len(ARG)>11 else 3; SYM=1; SQ=1e-4; torch.set_num_threads(TH); t0=time.time()
say=lambda *a: print(*a,f'[{time.time()-t0:.0f}s]',flush=True); S=pickle.load(open(f,'rb'))[0]; p=torch.stack(list(torch.load(gp))); proj=(torch.eye(NPT,dtype=T64)+reversal())/2; p=p@proj.T; R=Rows(H,g)
def rev(X):
    """half turn of a density of edge rows: columns in reverse order, the two rows exchanged"""
    n=X.dim(); X=X.permute(*range(n-1,-1,-1)); return X.reshape([4]*(2*n)).permute(*[v for i in range(n) for v in (2*i+1,2*i)]).reshape([16]*n)
def field(EV,p,prev):
    """derivative of the touched energy with respect to all path values (made symmetric under the half turn), and the energy. The densities of the strip under the derivative are not compressed"""
    pd=p.detach(); D=[x.detach() for x in (lambda q: (q[0],q[1],*q[2],*q[3]))(R.dens(EV))]; gr=[]; r4=lambda x: x.reshape([16]*(len(x.reshape(-1)).bit_length()//4)); shp=[x.shape for x in D]; D=[r4(x) for x in D]
    for s,idx in (('l',(0,2,3)),('u',(1,4,5))):
        X=[x.clone().requires_grad_(i in idx) for i,x in enumerate(D)]; Ed=prev.project(X[0],X[1],[X[2],X[3]],[X[4],X[5]],s); e=energy(Ed,pd[0],pd[1],g,sym=False,fast='field'); e.backward(); gr.append([X[i].grad for i in idx])
    (gl,l0,l1),(gu,u0,u1)=gr; asym=float((gl-rev(gu)).norm()/gl.norm())
    if SYM: gl=(gl+rev(gu))/2; gu=rev(gl); l0=(l0+rev(u1))/2; u1=rev(l0); l1=(l1+rev(u0))/2; u0=rev(l1)
    ev={k:{h:x.clone().requires_grad_(True) for h,x in v.items()} for k,v in EV.items()}; q=R.dens(ev); q=[q[0],q[1],*q[2],*q[3]]; torch.autograd.backward(q,[v.reshape(z) for v,z in zip((gl,gu,l0,l1,u0,u1),shp)])
    return {k:{h:x.grad.numpy() for h,x in v.items()} for k,v in ev.items()},float(e.detach()),asym
def operator(c):
    cl=[]
    for d in (R.k12,R.k9):
        for k,v in d.items(): cl.append((tuple(sorted(v)),c[k],R.ops[k][2],R.ops[k][3]))
    return mf.Field(R.n,{b:(g if w=='g' else 1.) for b,w in R.plain.items()},cl,FT)
plain=lambda: R.pl['1']+g*R.pl['g']; cross=lambda e: g+(-.375-e)/(-.565)
r4=lambda x: x.reshape([16]*(len(x.reshape(-1)).bit_length()//4))
def symmetric(D):
    L,U,(l0,l1),(u0,u1)=D; L,U,l0,l1,u0,u1=map(r4,(L,U,l0,l1,u0,u1)); a=float((L-rev(U)).norm()/L.norm()); L=(L+rev(U))/2; l0=(l0+rev(u1))/2; l1=(l1+rev(u0))/2; return (L,rev(L),[l0,l1],[rev(l1),rev(l0)]),a
def new_edges(D,p,prev,n=1):
    E=prev
    for k in range(n): env=Edge.environments(*D,p,g,prev=E); E=Edge.balanced(env,TOL,floor=1e-3)
    return E,env[1][4]
if __name__=='__main__':
    show=lambda e: f'energy {(e+plain())/R.n:.7f} crossing {cross((e+plain())/R.n):.6f}'; MIX=float(ARG[12]) if len(ARG)>12 else .6; c0=None; Ed=None
    PRE=int(ARG[13]) if len(ARG)>13 else 0
    if PRE:
        while S.size()[0]<M_: S.expand(M_)
    for k in range(PRE): S.sweep()
    if PRE: say('first sweeps in the old field %.7f'%(S.energy()/R.n),S.size())
    if len(ARG)>14: c0=pickle.load(open(ARG[14],'rb'))[3]
    for r in range(NR+1):
        EV=R.values(S.AL); D,a=symmetric(R.dens(EV)); say(f'round {r}: densities',S.size(),f'not symmetric by {a:.4f}'); Ed,e=new_edges(D,p,Ed,1 if Ed else 2); say('  ranks',[len(q) for y in Ed.q for q in y],show(e))
        for k in range(2): p,q=optimise(Ed,p,SEC/2,g,S_=proj,say=lambda *a:0,sym=True); torch.save(p,OUT+'_p.pt'); Ed,e=new_edges(D,p,Ed); say(f'  {q} evaluations, new gates',show(e))
        pickle.dump((S,S.H,p,c0),open(OUT+'_state.pkl','wb'))
        if r==NR: break
        c,e,asym=field(EV,p,Ed); say('  field',show(e)); c0=c if c0 is None else {k:{h:MIX*c[k][h]+(1-MIX)*c0[k][h] for h in c[k]} for k in c}; F=operator(c0); Z=copy.deepcopy(S)
        if Z.size()[0]>100: Z.truncate(100)
        setfield(Z,F); F=squeeze(Z,F,SQ); setfield(S,F); pickle.dump((Z,F,p,c0),open(OUT+'_field.pkl','wb')); say('  channels',[sum(q.values()) for q in F.count])
        while S.size()[0]<M_: S.expand(M_); [S.sweep() for _ in range(3)]
        for k in range(SW): S.sweep()
        say('  strip in the field %.6f'%(S.energy()/R.n),S.size())
