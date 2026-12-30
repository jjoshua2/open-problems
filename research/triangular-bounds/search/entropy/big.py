"""joint fixed point for larger clusters with threefold symmetry (single precision, C helper for the exchanges)"""
import os,sys,time,math,pickle,ctypes,gc
import numpy as np
sys.path.insert(0,'/root/w')
src=open('/root/w/lts/floor.py').read().split('class Basis:')[0]; exec(src.split('#BEGIN')[0]+src.split('#BEGIN',1)[1])
lib=ctypes.CDLL('/root/w/big/sw.so'); f32=np.float32
def csw(rp,w,S,dt):
    """argument block for the C routine: exchanges w on the paths of spin S"""
    key=(rp.N,tuple(w),S,dt); 
    if key not in CSW:
        q=[]
        for j in w:
            k2=(rp.N,j,S,dt)
            if k2 not in CS1: i,k,c,o,f=rp.swap(j,S); CS1[k2]=(i.astype(np.int32),k.astype(np.int32),c[:,0].astype(dt),o[:,0].astype(dt),f.astype(np.int32))
            q.append(CS1[k2])
        P=ctypes.c_void_p*len(w); CSW[key]=(len(w),*[P(*[x[t].ctypes.data for x in q]) for t in range(4)],np.array([len(x[0]) for x in q],np.int64),P(*[x[4].ctypes.data for x in q]),np.array([len(x[4]) for x in q],np.int64))
    return CSW[key]
CSW={};CS1={}; MIX=float(os.environ.get('MIX','1'))
def swaps(rp,w,S,V):
    """in place"""
    if not len(w): return V
    assert V.flags.c_contiguous; n,I,K,C,O,ln,F,fl=csw(rp,w,S,V.dtype.type); (lib.swaps32 if V.dtype==f32 else lib.swaps64)(V.ctypes.data_as(ctypes.c_void_p),ctypes.c_long(V.shape[0]),ctypes.c_long(V.shape[1]),ctypes.c_int(n),I,K,C,O,ln.ctypes.data_as(ctypes.c_void_p),F,fl.ctypes.data_as(ctypes.c_void_p)); return V
def cholqr(Y,k=2):
    import scipy.linalg as sl
    for _ in range(k): R=sl.cholesky(Y.T@Y,lower=False,overwrite_a=True,check_finite=False); Y=sl.solve_triangular(R,Y.T,trans='T',lower=False,overwrite_b=False,check_finite=False).T
    return np.ascontiguousarray(Y)
class Big:
    def __init__(s,P,turn,mirror,classes,J2=0.,log=print):
        N=len(P); s.P=P; s.N=N; s.R=paths(N); s.B=paths(N-1); s.J2=J2; s.log=log; wr=word([P.index(turn(p)) for p in P]); wm=word([P.index(mirror(p)) for p in P]); cyc=lambda f:tuple(len(o) for o in {frozenset([p,f(p),f(f(p))]) for p in P}); rng=np.random.default_rng(0); s.blk=[]; s.U=[]
        def fixed(cy,k):
            p=[1]+[0]*k
            for l in cy: p=[p[i]+(p[i-l] if i>=l else 0) for i in range(k+1)]
            return p[k]
        for S,n in s.R.dim.items():
            k=(N-S)//2; a,b,c=(fixed(q,k)-(fixed(q,k-1) if k else 0) for q in ((1,)*N,cyc(turn),cyc(mirror))); tot=0
            for kind,d in enumerate(((a+2*b+3*c)//6,(a+2*b-3*c)//6,(a-b)//3)):
                if d==0: continue
                def Pj(V): x=swaps(s.R,wr,S,V.copy()); Y=V+x if kind<2 else 2*V-x; swaps(s.R,wr,S,x); Y=(Y+x)/3 if kind<2 else (Y-x)/3; z=swaps(s.R,wm,S,Y.copy()); return (Y-z)/2 if kind==1 else (Y+z)/2
                Y=cholqr(Pj(rng.normal(size=(n,d)))); Y=cholqr(Pj(Y),1); L=[Y.astype(f32)]
                if kind==2: L.append(((swaps(s.R,wr,S,Y.copy())+Y/2)*(2/3**.5)).astype(f32))
                s.blk.append((S,len(L),d)); s.U.append(L); tot+=len(L)*d
            assert tot==n
        s.moves=[lambda p:p,turn,lambda p:turn(turn(p)),mirror,lambda p:mirror(turn(p)),lambda p:mirror(turn(turn(p)))]; log('basis done, blocks up to',max(b[2] for b in s.blk)); s.reg=[]
        # overlaps: (sites, images, kept); cheapest images under the symmetries of the cluster
        fr=lambda R:word([P.index(p) for p in R]+[i for i,p in enumerate(P) if p not in R]); done=set(); B=[]
        for J,V in ((1.,((1,0),(0,1),(1,-1))),(J2,((1,1),(2,-1),(1,-2)))):
            if J: b=[(p,(p[0]+x,p[1]+y)) for p in P for x,y in V if (p[0]+x,p[1]+y) in P]; B+=[(q,3*J/len(b)) for q in b]
        for q in classes:
            a=sorted(q); kept=set(q)==set(q.values()); best=None
            for f1 in s.moves:
                for f2 in ((f1,) if kept else s.moves):
                    mp={f1(p):f2(q[p]) for p in a}; R=[p for p in P if p in mp]; I=[mp[p] for p in R]; c=len(fr(R))+(0 if kept else len(fr(I)))
                    if best is None or c<best[0]: best=(c,R,I)
            c,R,I=best; rp=paths(len(R)); H={S:np.zeros((n,n)) for S,n in rp.dim.items()}
            for b,w in B:
                if frozenset(b) in done: continue
                im=[(f(b[0]),f(b[1])) for f in s.moves]; ins=[x for x in im if x[0] in R and x[1] in R]
                if ins:
                    o={frozenset(x) for x in im}; done|=o; l=list(range(len(R))); i,j=R.index(ins[0][0]),R.index(ins[0][1]); l[i],l[j]=j,i; wd=word(l)
                    for S,n in rp.dim.items(): e=np.eye(n); H[S]+=w*len(o)*(.5*swaps(rp,wd,S,e.copy())-.25*e)
            D={S:swaps(rp,word([R.index(p) for p in I]),S,np.eye(n)) for S,n in rp.dim.items()} if kept else None
            npl=len({(tuple(sorted(f(p) for p in R)),) if kept else (tuple(f(p) for p in R),tuple(f(p) for p in I)) for f in s.moves}) if kept else 3
            s.reg.append(dict(sites=R,image=I,kept=kept,rp=rp,H=H,D=D,wa=fr(R),wb=None if kept else fr(I),npl=npl)); log('overlap',len(R),'kept' if kept else 'pair','exchanges',c,'placements',npl)
        assert len(done)==len(B),(len(done),len(B))
    def lift(s,X,L,T):
        """blocks of -K/T + average of L"""
        ct=s.R.cut(s.N-1); A=[]; ops=[]
        for r,x in zip(s.reg,X):
            ops.append((r['rp'],r['wa'],{S:(-(x[S]+r['H'][S])/T).astype(f32) for S in x}))
            if not r['kept']: ops.append((r['rp'],r['wb'],{S:(x[S]/T).astype(f32) for S in x}))
        for (S,g,d),us in zip(s.blk,s.U):
            Z=None
            for u_ in us:
                W=np.empty_like(u_)
                if L is None: W[:]=0
                else:
                    for q,l in ct[S]: np.matmul(L[q],u_[l],out=W[l])
                for rp,w,x in ops:
                    v=swaps(s.R,w,S,u_.copy()); Y=np.empty_like(v)
                    for q,l in s.R.cut(rp.N)[S]: np.matmul(x[q],v[l],out=Y[l])
                    swaps(s.R,w[::-1],S,Y); W+=Y
                z=u_.T@W; Z=z if Z is None else Z+z
            A.append((Z+Z.T)*f32(.5/g))
        return A
    def lower(s,E,z,cut=1e-9,regions=True):
        """marginals of exp(A)/Z on B and on the regions"""
        zero=lambda rp:{q:np.zeros((n,n),f32) for q,n in rp.dim.items()}; R=zero(s.B); M=[[zero(r['rp'])]+([] if r['kept'] else [zero(r['rp'])]) for r in s.reg] if regions else None; ct=s.R.cut(s.N-1); keep=[0,0]
        for (S,g,d),us,(w,V) in zip(s.blk,s.U,E):
            j=int(np.searchsorted(w,z+math.log(cut)-0.)); keep[0]+=(d-j)*g; keep[1]+=d*g
            if j==d: continue
            f=V[:,j:]*np.exp((w[j:].astype(float)-z)/2).astype(f32)
            for u_ in us:
                G=u_@f
                for q,l in ct[S]: y=G[l]; R[q]+=f32((S+1)/(q+1))*(y@y.T)
                if regions:
                    for r,m in zip(s.reg,M):
                        for wd,o in zip((r['wa'],r['wb']),m):
                            Y=swaps(s.R,wd,S,G.copy())
                            for q,l in s.R.cut(r['rp'].N)[S]: y=Y[l]; o[q]+=f32((S+1)/(q+1))*(y@y.T)
        s.keep=keep[0]/keep[1]; return R,M
    def run(s,X,L,T,sec,save,m=5,alpha=.15,beta=8.,clip=1e-6,every=1,tol=1e-5,maxit=10**6,start=None,sketch=256,freeze=0):
        t0=time.time(); lt=math.log(T); hist=[]; k=0; zero=lambda rp:{q:np.zeros((n,n)) for q,n in rp.dim.items()}; X=X or [zero(r['rp']) for r in s.reg]; W0=None; rng=np.random.default_rng(3)
        while time.time()-t0<sec and k<maxit:
            k+=1; T=math.exp(lt); tt=[time.time()]; A=s.lift(X,L,T) if L is not None or start is None else start(s); tt.append(time.time())
            E=[np.linalg.eigh(a) for a in A]; del A; top=max(float(w[-1]) for w,_ in E); z=top+math.log(sum((S+1)*g*np.exp(w.astype(float)-top).sum() for (w,_),(S,g,_) in zip(E,s.blk))); SA=-sum((S+1)*g*float(((w-z)*np.exp(w.astype(float)-z)).sum()) for (w,_),(S,g,_) in zip(E,s.blk)); tt.append(time.time())
            R,M=s.lower(E,z); del E; tt.append(time.time()); ev={}
            for q in list(R): ev[q]=np.linalg.eigh(R.pop(q))
            mx=max(float(w[-1]) for w,_ in ev.values()); SB=0.; tt.append(time.time())
            for q,(w,v) in ev.items(): w=w.astype(float); w=w[w>0]; SB-=(q+1)*float((w*np.log(w)).sum())
            SC=SA-SB; new={}
            if W0 is None: W0={'O':{q:rng.normal(size=(len(w),min(sketch,len(w)))).astype(f32) if len(w)>sketch else np.eye(len(w),dtype=f32) for q,(w,v) in ev.items()},'s':{q:(1. if len(w)<=sketch else sketch**-.5) for q,(w,v) in ev.items()}}; W0['h']={q:((q+1)**.25*np.maximum(w.astype(float),clip*mx)**.25,v) for q,(w,v) in ev.items()}; W0['hO']={q:v@((h.astype(f32)[:,None])*(v.T@W0['O'][q])) for q,(h,v) in W0['h'].items()}
            for q in list(ev): w,v=ev[q]; new[q]=(v*np.log(np.maximum(w.astype(float),clip*mx)).astype(f32))@v.T; ev[q]=None
            if L is None: L=new; s.log(f'{k:3d} {time.time()-t0:6.0f} s value {-T*z:.6f} T {T:.5f} S(c|B) {SC:+.5f}  first L',[round(b-a) for a,b in zip(tt,tt[1:])]); continue
            vecs=[]; resX=[]; gs=[]; wx=[]
            for j,(r,mm) in enumerate(zip(s.reg,M)):
                res={}; g1=0.; er=[{q:np.linalg.eigh(x.astype(float)) for q,x in o.items()} for o in mm]; mr=max(w[-1] for w,_ in er[0].values()); lnm=[{q:(v*np.log(np.maximum(w,1e-7*mr)))@v.T for q,(w,v) in e.items()} for e in er]
                if 'X' not in W0 or len(W0['X'])<=j: W0.setdefault('X',[]).append({q:(q+1)**.25*(v*np.maximum(w,1e-12)**.25)@v.T/(T*r['npl']*2)**.5 for q,(w,v) in er[0].items()})
                for q in lnm[0]:
                    if r['kept']: D=r['D'][q]; d=lnm[0][q]-D[...]@lnm[0][q]@D.T; x=mm[0][q]-D@mm[0][q]@D.T; res[q]=2*alpha*r['npl']*T*d
                    else: d=lnm[0][q]-lnm[1][q]; x=mm[0][q]-mm[1][q]; res[q]=alpha*r['npl']*T*d
                    g1+=(q+1)*float((x.astype(float)**2).sum()); w=W0['X'][j][q]; vecs.append((w@res[q]@w).ravel().astype(f32))
                gs.append(g1**.5); resX.append(res)
            pk={}
            for q in L:
                D=new[q]-L[q]; h,v=W0['h'][q]; y=v@(h.astype(f32)[:,None]*(v.T@(D@W0['hO'][q])))*f32(W0['s'][q]); vecs.append(y.ravel()); pk[q]=(np.tril(L[q],-1)+np.triu(D,1),L[q].diagonal().copy(),D.diagonal().copy()); del D; L[q]=None
            del new; rl=-beta*SC if k>freeze else 0.; vecs.append(np.array([rl*.1],f32)); vec=np.concatenate(vecs); r_=float(np.linalg.norm(vec)); hist.append((X,resX,pk,lt,rl,vec)); hist=hist[-m:]
            G=np.array([[float(np.dot(a[5],b[5])) for a in hist] for b in hist]); G+=1e-8*np.trace(G)/len(G)*np.eye(len(G)); c=np.linalg.solve(G,np.ones(len(G))); c/=c.sum()
            if abs(c).max()>30: hist=hist[-2:]; c=np.array([0.,1.])[-len(hist):]
            Tn=T; X=[{q:sum(ci*(h[0][j][q]+h[1][j][q]) for ci,h in zip(c,hist)) for q in X[j]} for j in range(len(X))]; l2=float(sum(ci*(h[3]+h[4]) for ci,h in zip(c,hist))); lt=min(max(l2,lt-.15),lt+.15)
            for j,r in enumerate(s.reg):
                for q in X[j]:
                    v=(X[j][q]+X[j][q].T)/2
                    if r['kept']: D=r['D'][q]; v=(v-D@v@D.T)/2
                    X[j][q]=v
            L={}
            for q in pk:
                Mx=sum(f32(ci)*h[2][q][0] for ci,h in zip(c,hist)); dg=sum(f32(ci)*(h[2][q][1]+f32(MIX)*h[2][q][2]) for ci,h in zip(c,hist)); lo=np.tril(Mx,-1)+f32(MIX)*np.triu(Mx,1).T; lo+=lo.T; i=np.arange(len(lo)); lo[i,i]=dg; L[q]=lo; del Mx,lo
            tt.append(time.time())
            if k%every==0: s.log(f'{k:3d} {time.time()-t0:6.0f} s value {-Tn*z:.6f} T {Tn:.5f} S(c|B) {SC:+.5f} |grad| '+' '.join('%.1e'%x for x in gs)+f' |r| {r_:.1e} kept {s.keep:.2f}',[round(b-a) for a,b in zip(tt,tt[1:])]); pickle.dump(dict(P=s.P,over=[(r['sites'],r['image'],r['kept']) for r in s.reg],X=X,L=L,T=math.exp(lt),value=-Tn*z,S=SC,J2=s.J2),open(save+'.tmp','wb'),protocol=5); os.replace(save+'.tmp',save)
            if r_<tol: break
        return X,L,math.exp(lt)
SET={'16':(lambda p:(-p[0]-p[1],p[0]),lambda p:(p[0]+p[1],-p[1])),'12':(lambda p:(4-p[0]-p[1],p[0]),lambda p:(p[1],p[0])),'18':(lambda p:(5-p[0]-p[1],p[0]),lambda p:(p[1],p[0]))}
def best_order(P,c,turn,mirror,classes):
    import itertools
    orb=[]; left=set(P)-{c,turn(c),turn(turn(c))}
    while left: p=min(left); o=[p] if turn(p)==p else [p,turn(p),turn(turn(p))]; orb.append(o); left-=set(o)
    best=None
    for pm in itertools.permutations(range(len(orb))):
        for sh in itertools.product(*[range(len(orb[i])) for i in pm]):
            o=[p for i,t in zip(pm,sh) for p in orb[i][t:]+orb[i][:t]]+[turn(c),turn(turn(c)),c]; k=len(word([o.index(mirror(p)) for p in o]))
            if best is None or k<best[0]: best=(k,o)
    return best[1]
def cheap_order(P,c,turn,mirror,classes,n=4000,seed=1):
    """random search for a site order (orbits of three together, c last) with few exchanges"""
    rng=np.random.default_rng(seed); orb=[]; left=set(P)-{c,turn(c),turn(turn(c))}; moves=[lambda p:p,turn,lambda p:turn(turn(p)),mirror,lambda p:mirror(turn(p)),lambda p:mirror(turn(turn(p)))]
    while left: p=min(left); o=[p] if turn(p)==p else [p,turn(p),turn(turn(p))]; orb.append(o); left-=set(o)
    alt=[]
    for q in classes:
        a=sorted(q); kept=set(q)==set(q.values()); alt.append((kept,list({frozenset({f1(p):f2(q[p]) for p in a}.items()) for f1 in moves for f2 in ((f1,) if kept else moves)})))
    def front(o,R): return word([o.index(p) for p in R]+[i for i,p in enumerate(o) if p not in R])
    def inv(l): return sum(1 for i in range(len(l)) for j in range(i) if l[j]>l[i])
    def cost(o):
        at={p:i for i,p in enumerate(o)}; t=.3*inv([at[mirror(p)] for p in o])
        for kept,al in alt:
            b=1e9
            for z in al:
                mp=dict(z); R=[p for p in o if p in mp]; rest=[at[p] for p in o if p not in mp]; k=inv([at[p] for p in R]+rest)
                if not kept: I=[mp[p] for p in R]; k+=inv([at[p] for p in I]+[i for i,p in enumerate(o) if p not in set(I)])
                b=min(b,k)
            t+=b
        return t
    def build(pm,sh): return [p for i,t in zip(pm,sh) for p in orb[i][t:]+orb[i][:t]]+[turn(c),turn(turn(c)),c]
    pm=list(range(len(orb))); sh=[0]*len(orb); cur=cost(build(pm,sh)); best=(cur,build(pm,sh))
    for k in range(n):
        p2,s2=pm[:],sh[:]
        if rng.random()<.6: i,j=rng.integers(len(orb),size=2); p2[i],p2[j]=p2[j],p2[i]; s2[i],s2[j]=s2[j],s2[i]
        else: i=rng.integers(len(orb)); s2[i]=int(rng.integers(len(orb[p2[i]])))
        x=cost(build(p2,s2)); t=6*(1-k/n)+.01
        if x<=cur or rng.random()<math.exp((cur-x)/t):
            pm,sh,cur=p2,s2,x
            if x<best[0]: best=(x,build(pm,sh))
    return best[1]
if __name__=='__main__':
    from runsf import CL, corner
    from ent import geometry
    a=dict(x.split('=') for x in sys.argv[1:]); n=a.get('n','16'); P,c=CL[n]; c=corner(P); tn,mi=SET[n]; t=time.time(); lg=lambda *x:print(round(time.time()-t,1),*x,flush=True); sym,cl=geometry(P,int(a.get('min',10))); cl=[q for q in cl if len(q)>=int(a.get('min',10))]
    P=best_order(P,c,tn,mi,cl) if 'oldorder' in a else cheap_order(P,c,tn,mi,cl,int(a.get('tries',1500))); lg('order',P); s=Big(P,tn,mi,cl,float(a.get('J2',0)),lg); X=L=None; T=float(a.get('T',.075)); st=None
    if 'start' in a: q=pickle.load(open(a['start'],'rb')); assert q['P']==P; X,L=q['X'],q['L']; T=float(a.get('T',q['T']))
    elif 'be' in a:
        be=float(a['be'])
        def st(s): Z=[{S:np.zeros((k,k)) for S,k in r['rp'].dim.items()} for r in s.reg]; return s.lift(Z,None,1/be)
    s.run(X,L,T,float(a.get('sec',60)),a.get('save','b'+n+'.pkl'),m=int(a.get('m',5)),alpha=float(a.get('alpha',.15)),beta=float(a.get('beta',8)),clip=float(a.get('clip',1e-6)),every=int(a.get('every',1)),maxit=int(a.get('maxit',10**6)),start=st,tol=float(a.get('tol',1e-5)),freeze=int(a.get('freeze',0)))
