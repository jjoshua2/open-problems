"""screen.py CELL : does a frozen rounds state hold its published energy once the spins have settled? CELL like fcc_178_P_89_89_40.
64 walkers. Positions start uniform at random and relax. Then the spins are set from opposite sides: 32 walkers with neighbours alternating as far as 4,000 greedy swaps get (high D), 32 with the up electrons on one side of the cell (low D).
A block is 10 drift moves, 5 plain moves and 40 tries to exchange a random up and down electron (accepted on |psi|^2). D = opposite minus same spin pairs within 2 rs.
Warm-up: at least 40 and at most 240 blocks. It ends when the means of D over the last 20 blocks agree between the groups within 2 combined errors. The rule looks at D only, never at the energy. Then 32 blocks with one energy each (2,048 samples), or 16 when the settled D is within 3 errors of D at the end of the published run. Saved after every block."""
import sys,os,json,time,numpy as np
root=os.environ.get('ROUNDS','/home/claude/rold/qmbl-gas-rounds-spin'); Q=os.environ.get('RQ','/home/claude/rq/research/heg3d-fcc/claude-q15-rounds'); sys.path[:0]=[root+'/train',root]
from engine import Engine
nm=sys.argv[1]; _,n,_,u,dn,rs=nm.split('_'); n,u,dn,rs=int(n),int(u),int(dn),int(rs); ck=f'runs/scr_{nm}.ck.npz'; G,W,NS,P=32,64,40,32
LP=os.environ.get('LASTPOS','/mnt/project-files/heg3d-fcc-checks/rounds-last-positions')+'/o'
sf=f'runs/scr_{nm}.seed'; 
if not os.path.exists(sf): open(sf,'w').write(str(int.from_bytes(os.urandom(6),'big')))
seed=int(open(sf).read()); inst=dict(model='HEG3D',lattice='fcc',n_sites=n,boundary='P',params=dict(N_up=u,N_dn=dn,rs=rs,twist='Gamma')); p=dict(np.load(f'{Q}/states/{nm}/params.npz')); E=Engine(inst,p,'double'); T0=time.time()
s=lambda k,j:int(np.random.default_rng([seed,k,j]).integers(2**62)); A=np.array([[0,1,1],[1,0,1],[1,1,0]],float)*(4*np.pi/3*n*rs**3/2)**(1/3); Ai=np.linalg.inv(A); S=np.array([[i,j,k] for i in(-1,0,1) for j in(-1,0,1) for k in(-1,0,1)])@A; iu=np.triu_indices(n,1); sp=np.arange(n)<u; same=(sp[:,None]==sp[None])[iu]
def near(r): d=(r[:,None]-r[None])[iu]; d=d-np.round(d@Ai)@A; q=np.linalg.norm(d,axis=1); m=np.where(q<4*rs)[0]; return m[np.min([np.linalg.norm(d[m]+v,axis=1) for v in S],0)<2*rs]
def D(x): return np.array([float((~same[m]).sum())-same[m].sum() for m in map(near,x.reshape(-1,n,3))])
def setspins(x,r):
    y=x.reshape(W,n,3).copy()
    for w in range(W):
        q=y[w]
        if w<G:
            m=near(q); N=np.zeros((n,n)); N[iu[0][m],iu[1][m]]=1; N+=N.T; z=np.where(sp,1,-1).astype(float); z=z[r.permutation(n)]; h=N@z
            for t in range(4000):
                a,b=r.integers(n,size=2)
                if z[a]!=z[b] and 2*(-z[a]*h[a]-z[b]*h[b])-4*N[a,b]<0: h-=2*z[a]*N[a]+2*z[b]*N[b]; z[a],z[b]=-z[a],-z[b]
        else: v=r.integers(3); f=(q@Ai)[:,v]; f=(f-r.random())%1; z=np.where(np.argsort(np.argsort(f))<u,1,-1)
        y[w]=np.concatenate([q[z>0],q[z<0]])
    return y.reshape(W,-1)
def swaps(x,la,k):
    r=np.random.default_rng([seed,4,k]); c=0; w=np.arange(W)
    for t in range(NS):
        i=r.integers(u,size=W); j=u+r.integers(dn,size=W); y=x.reshape(W,n,3).copy(); y[w,i],y[w,j]=y[w,j].copy(),y[w,i].copy(); y=y.reshape(W,-1); l=E.run(p,y)[0]; a=np.log(r.random(W))<2*(l-la); x[a]=y[a]; la[a]=l[a]; c+=a.mean()
    return x,la,c/NS
def relax(x,tag,ref=None):
    t=1e-4*rs**2; j=0; todo=np.arange(W); L=np.zeros(W)
    while len(todo) and j<60:
        x[todo],la,a=E.sample(p,x[todo],t,40,s(j,tag),drift=0); t=min(t*np.exp(a-.4),.0011*rs**2)
        if j>=2: x[todo],la,_=E.sample(p,x[todo],.009*rs**2,20,s(j,tag+1))
        L[todo]=la; j+=1
        if j>=6 and ref is None: ref=np.median(L)
        if ref is not None: todo=todo[la<ref-40]
    return x,ref,j,len(todo)
if os.path.exists(ck): z=dict(np.load(ck)); x,ta,k,B,e,d=z['x'],float(z['ta']),int(z['k']),int(z['B']),list(z['e']),list(z['d'])
else:
    r=np.random.default_rng([seed,1]); x=(r.random((W,n,3))*E.cell.box*rs).reshape(W,-1); x,ref,j,bad=relax(x,10); x=setspins(x,r); d0=D(x); x,_,j2,bad2=relax(x,20,ref); ta=.009*rs**2; k=0; B=-1; e=[]; d=[D(x)]
    print(f'{nm} relaxed in {j}+{j2} rounds, left {bad2}; D when set {d0[:G].mean():.0f} {d0[G:].mean():.0f}, after relaxing {d[0][:G].mean():.0f} {d[0][G:].mean():.0f} t {time.time()-T0:.0f}',flush=True); assert bad2==0
se=lambda q:q.std(ddof=1)/len(q)**.5
import glob; lf=[f for f in glob.glob(LP+f'{n}*_{rs}.json.ck.npz')]; X=np.load(lf[0])['x'][:256] if len(lf)==1 else None; Dp=D(X) if X is not None else None
def passes(q): return P if Dp is None or abs(q.mean()-Dp.mean())>3*(se(q)**2+se(Dp)**2)**.5 else P//2
np_=P if B<0 or len(d)<B+1 else passes(np.array(d[B-19:B+1]).mean(0))
while len(e)<np_:
    x,_,a=E.sample(p,x,ta,10,s(k,0)); x,la,b=E.sample(p,x,ta/8,5,s(k,1),drift=0); x,la,c=swaps(x,la,k); d.append(D(x)); k+=1
    if B<0:
        ta*=np.exp(a-.6); q=np.array(d[-20:]).mean(0); g=q[:G].mean()-q[G:].mean(); sg=(se(q[:G])**2+se(q[G:])**2)**.5
        if k%10==0: print(f'{nm} warm-up {k}: D {q[:G].mean():.1f} {q[G:].mean():.1f} +- {se(q[G:]):.1f} acc {a:.2f} {b:.2f} swap {c:.2f} t {time.time()-T0:.0f}',flush=True)
        if (k>=40 and abs(g)<2*sg) or k>=240: B=k; print(f'{nm} warm-up ends after {k} blocks, D differs by {g:.1f} +- {sg:.1f}; settled {q.mean():.1f} +- {se(q):.1f}, end of the published run '+('%.1f +- %.1f'%(Dp.mean(),se(Dp)) if Dp is not None else 'unknown'),flush=True); np_=passes(q)
    else: e.append(E.energy(p,x)[0]/n*1e6)
    np.savez(ck+'.t.npz',x=x,ta=ta,k=k,B=B,e=np.array(e),d=np.array(d)); os.replace(ck+'.t.npz',ck)
e=np.array(e); m=e.mean(0); q=np.array(d[B+1:]).mean(0); h=np_//2; hd=np.array(d[B+1:])
pub=[json.load(open(f)) for f in glob.glob(f'{Q}/logs/o{n}*_{rs}.json')]; pb=pub[0] if len(pub)==1 else None
R=dict(cell=nm,energy=m.mean(),error=se(m),high=m[:G].mean(),high_se=se(m[:G]),low=m[G:].mean(),low_se=se(m[G:]),D_high=q[:G].mean(),D_low=q[G:].mean(),D_se=se(q[G:]),D_halves=[hd[:h].mean(),hd[h:].mean()],warm=B,samples=e.size,seconds=time.time()-T0,seed=seed)
if Dp is not None: R.update(D_published=Dp.mean(),D_published_se=se(Dp))
if pb: R.update(published=pb['energy'],published_se=pb['error'],shift=m.mean()-pb['energy'],shift_se=(se(m)**2+pb['error']**2)**.5)
json.dump(R,open(f'runs/scr_{nm}.json','w'),indent=1); print('RESULT',{a:(round(float(b),2) if isinstance(b,(float,np.floating)) else b) for a,b in R.items() if a!='D_halves'},flush=True)
