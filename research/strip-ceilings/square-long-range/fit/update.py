"""new strip state for given couplings and gates: derivative of the energy in the strings, as couplings of the strip, then a ground-state search.
update.py state.pkl fit.pkl R r D out.pkl [cycles] [--ops n] [--keep x]"""
import sys; from adj import *
import u1
from heff import project
B4=np.array([[[1,0],[0,1]],[[0,1],[1,0]],[[0,1],[-1,0]],[[1,0],[0,-1]]],float); LET='IXJZ'
def pauli(O,n):
    """(P,2^n,2^n) matrices -> (4^n,P) coefficients in products of I, X, J, Z"""
    t=O.reshape([len(O)]+[2]*(2*n))
    for k in range(n): t=np.tensordot(t,B4/2,([1,1+n-k],[1,2]))
    return t.reshape(len(O),-1).T
def collect(out,th,v,H,edge,opens,flips,pats,G,scale,small):
    """adds scale * sum_p <G_p, F_p> as strings: the operator on the open sites is G_p^T, the rotations are expanded to pairs"""
    n=len(opens); R,r=th.R,th.r; xs=[x for x,_ in flips]+[x for x,_ in opens]; phys=lambda s:(s[0],s[1] if edge=='b' else H-1-s[1]); sites=[]; al=[]
    for x in range(min(xs)-R,max(xs)+R+1):
        for a in range(r):
            if (x,a) in opens: continue
            t=np.zeros(len(pats)); hit=False
            for q,f in enumerate(flips):
                z=th.J(f,(x,a))
                if z is not None and v[z[0]]!=0: t+=-2*z[1]*v[z[0]]*pats[:,q]; hit=True
            if hit: sites.append((x,a)); al.append(t)
    C=pauli(G.transpose(0,2,1),n)*scale if n else G.reshape(1,-1)*scale; al=np.array(al).reshape(len(sites),len(pats)); w=np.cos(al).prod(0) if len(sites) else np.ones(len(pats)); T=np.tan(al); CW=C*w; names=[''.join(q) for q in itertools.product(LET,repeat=n)]
    odd=np.array([sum(l in 'XJ' for l in m)%2 for m in names],bool); base=lambda b:{phys(o):l for o,l in zip(opens,names[b]) if l!='I'}
    c0=CW.sum(1); c1=CW@T.T if len(sites) else np.zeros((len(names),0))
    for b in np.flatnonzero((abs(c0)>small)&~odd):
        if any(l!='I' for l in names[b]): project(base(b),H,out,float(c0[b]))
    for b,i in np.argwhere((abs(c1)>small)&odd[:,None]): project({**base(b),phys(sites[i]):'J'},H,out,float(c1[b,i]))
    ev=np.flatnonzero(~odd)
    for i in range(len(sites)):
        c2=(CW[ev]*T[i])@T[:i].T
        for b,j in np.argwhere(abs(c2)>small): project({**base(ev[b]),phys(sites[i]):'J',phys(sites[j]):'J'},H,out,float(c2[b,j]))
def strings(M,v,g,small=1e-5):
    """strip couplings: one edge computed, the other one its mirror image"""
    t=M.t; H=M.H; T={k:t.tensor(x) for k,x in M.tables(v).items()}
    for x in T.values(): x.requires_grad_(True)
    e=M.seam(M.rhos(T,t.tensor(v)),g); G=dict(zip(T,t.autograd.grad(e/4,list(T.values())))); half_={}      # one edge counts a quarter of its two-column sum per column
    for ed in 'tb':
        ot='b' if ed=='t' else 't'
        for k,(o,f) in JOBS.items():
            p=np.array(list(itertools.product((-1,0,1),repeat=len(f)))); collect(half_,M.th,v,H,ed,o,f,p,G[k].numpy(),1.,small)
        for nm in M.far: i,job,_,_=M.far[nm]; C=C6 if nm=='66' else JOBS[nm][1]; f=[(C[q][0],H-1-C[q][1]) for q in i]; p=np.array(list(itertools.product((-1,0,1),repeat=len(f)))); collect(half_,M.th,v,H,ot,[],f,p,G['far'+nm].numpy().reshape(-1,1,1),1.,small)
    # bonds off the edge rows
    val=[float(x[0,0,0]) for x in M.pool.map(task,[(f,None,v,None) for _,fs in M.inner for f in fs])]; i=0; Er=0.
    for (a,b),fs in M.inner:
        x,y,z=M.loc[a,b]; p=val[i:i+len(fs)]; i+=len(fs); pr=math.prod(p); Er+=(-(x+z)*pr+y)/4
        for l,c in (('X',-pr/4),('Z',-pr/4),('J',-1/4)): project({a:l,b:l},H,half_,c)      # YY = -JJ
        for k,(ed,_,f,pt) in enumerate(fs): collect(half_,M.th,v,H,ed,[],f,pt,np.array([[[-(x+z)/4*math.prod(p[:k]+p[k+1:])]]]),1.,small)
    return half_,(Er+float(e.detach())/2)/H
def save(out,S,M,v,g,lay):
    q=M.e2.Coupling(M.th.R,M.th.r); have=dict(zip(M.th.keys,v)); q.v=M.t.tensor([float(have[k]) for k in q.keys]); pickle.dump((S,{'t':q,'b':q},{e:[M.t.as_tensor(np.asarray(x)).clone() for x in g] for e in 'tb'},lay),open(out,'wb'))
if __name__=='__main__':
    a=sys.argv; path,fit,R,r,D,out=a[1],a[2],int(a[3]),int(a[4]),int(a[5]),a[6]; cyc=int(a[7]) if len(a)>7 and a[7].isdigit() else 1; ops=int(a[a.index('--ops')+1]) if '--ops' in a else 100; keep=float(a[a.index('--keep')+1]) if '--keep' in a else 7e-4; t0=time.time(); d=pickle.load(open(fit,'rb')); cur=path
    for c in range(cyc+1):
        M=Fit(cur,R,r); v=np.array([d[0].get(k,0.) for k in M.th.keys]); g=M.t.stack([M.t.as_tensor(np.asarray(q)) for q in d[1]]); S,cps,gs,lay=pickle.load(open(cur,'rb'))
        if c==cyc:
            e,_,g,_=M.value(v,g,14,False); print('final %.7f (gates refitted)'%e,f'{time.time()-t0:.0f}s',flush=True); M.pool.terminate(); save(out,S,M,v,g,lay); break
        w,e=strings(M,v,g); it=sorted(w.items(),key=lambda q:-abs(q[1])); sel=[[k[0],[tuple(z) for z in k[1]],float(x)] for k,x in it if abs(x)>keep][:ops]; print(c,'energy %.7f'%e,'strings',len(it),'kept',len(sel),'largest dropped %.1e'%(abs(it[len(sel)][1]) if len(it)>len(sel) else 0),f'{time.time()-t0:.0f}s',flush=True); M.pool.terminate()
        S=u1.optimise(M.H,sel,[(D,5)],log=lambda *q:print('  strip',*q,flush=True),S=S); cur=out; pickle.dump((S,cps,gs,lay),open(out,'wb'))
