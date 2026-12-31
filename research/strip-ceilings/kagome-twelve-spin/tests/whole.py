"""The kagome proof program against separate code: a random strip with full spin symmetry (13 states on a bond), the entry's gates or random ones, every one of the 48 bonds of a period
computed on its own from the lattice and the gates as README.md describes them: product of the two strips' density matrices in ordinary spin states, gates applied to it, bond measured.
python whole.py SEED fitted|random [run.py]"""
import sys,time,os; sys.path.insert(0,os.environ.get("OWN",os.path.join(os.path.dirname(os.path.abspath(__file__)),"..","shastry-sutherland","tests","separate"))); from own import *; t0=time.time(); seed=int(sys.argv[1]); kind=sys.argv[2]; rng=np.random.default_rng(seed); say=lambda *a: print(f'{time.time()-t0:6.1f}s',*a,flush=True)
path=sys.argv[3] if len(sys.argv)>3 else os.path.join(os.path.dirname(os.path.abspath(__file__)),"run.py"); m=load(path); H=4; n=24
gate=m.gate(); full=np.zeros((4096,4096))
if kind=='random':        # another invariant gate: the fitted one, turned by a product of rotations exp(t (S_i x S_j).S_k-like) = exchange operators of random pairs
    for _ in range(12):
        i,j=rng.choice(12,2,replace=False); k=rng.choice([x for x in range(12) if x not in (i,j)]); P=lambda a,b: m.swap(a,b)
        def turn(g,sec):      # exp(t A) with A the difference of the two cyclic exchanges of three spins: A^3 = -3 A
            at={s:q for q,s in enumerate(sec)}; c=[at[x] for x in P(i,j)[P(j,k)[sec]]]; d=[at[x] for x in P(j,k)[P(i,j)[sec]]]; A=lambda x: x[c]-x[d]; t=turn.t; w=math.sqrt(3); return g+math.sin(w*t)/w*A(g)+(1-math.cos(w*t))/3*A(A(g))
        turn.t=rng.uniform(-.5,.5); gate=[turn(g,sec) for g,sec in zip(gate,m.SECTOR)]
    for k in range(7): g=gate[k] if k<6 else .5*(gate[6]+gate[6][::-1,::-1]); gate[k]=g; gate[12-k]=g[::-1,::-1].copy()
for g,sec in zip(gate,m.SECTOR): full[np.ix_(sec,sec)]=g
A,B,C=0,1,2
# ---- lattice and state from the text. Site (x,y,l)
def triangles(xs,ys): return [((x,y,A),(x-d,y,B),(x,y-d,C)) for x in xs for y in ys for d in (0,1)]
def owner(s):
    """strip of a site: C sites in the last row of a strip go to the next strip for even x"""
    x,y,l=s; k=y//H; return k+1 if l==C and y%H==H-1 and x%2==0 else k
def spot(s):
    """position along the strip: columns in pairs, inside a pair ordered by x, then y, then A, B, C"""
    x,y,l=s; k=owner(s); cell=sorted([(u,v,q) for u in (0,1) for v in range(-1,H) for q in (A,B,C) if owner((u,v,q))==0]); assert len(cell)==n; return x//2*n+cell.index((x%2,y-k*H,l))
def layer(X,Y):
    """the gates at the seam between the rows Y-1 and Y, for the pairs of columns X; the spins of either strip in the order of the strip, lower strip first"""
    h=Y-1; out=[]
    for x in X: w=[s for u in (2*x,2*x+1) for s in ((u,h,A),(u,h,B),(u,h,C),(u,Y,A),(u-1,Y,B))]+[(2*x+1,h-1,C),(2*x,Y,C)]; out.append((sorted(w,key=lambda s:(owner(s),spot(s))),full))
    return out
m.Channel.RESET=1e-11      # weaker resets than in the program (1e-8), which reads densities that reach over a second period at different places
dims=random_dims(n); AL=random_blocks(rng,dims); e,d=m.upper_bound(AL,gate,say); say('program: energy per site %.14f, error at most %.1e'%(e,d))
ch=m.Channel(AL,lambda *a:0); mps=Mps(ch.A,ch.D,1e-11); say('own strip ready'); memo={}
def dens(k,sites):
    """density matrix of sites of strip k in the order given (it is the same for every strip and for shifts by two columns)"""
    pos=[spot(s) for s in sites]; assert all(owner(s)==k for s in sites); o=sorted(range(len(pos)),key=lambda i:pos[i]); s0=pos[o[0]]//n*n; key=tuple(pos[i]-s0 for i in o)
    if key not in memo: memo[key]=mps.density(key)
    K=len(pos); r=memo[key].reshape([2]*(2*K)); inv=[o.index(i) for i in range(K)]; return r.transpose(inv+[K+i for i in inv]).reshape(2**K,2**K)
def pairs(M):
    """matrix [ket ; bra] of k spins -> one leg 2 ket + bra per spin"""
    k=int(round(math.log2(len(M)))); return M.reshape([2]*(2*k)).transpose([v for i in range(k) for v in (i,k+i)]).reshape([4]*k)
def acts(G,keep):
    """rho -> G rho G^T with the outputs that are not in keep traced: legs (kept outputs ; inputs), 2 ket + bra each"""
    k=int(round(math.log2(len(G)))); g=G.reshape([2]*(2*k)); drop=[i for i in range(k) if i not in keep]; t=np.tensordot(g,g,(drop,drop)); r=len(keep)+k; return t.transpose([v for i in range(r) for v in (i,r+i)]).reshape([4]*r)
def contract(T):
    """T: [(array, labels)], every label twice; joins the pair with the smallest result first"""
    T=list(T); big=0
    while len(T)>1:
        c=[(len(set(a[1])^set(b[1]))-max(len(a[1]),len(b[1])),len(set(a[1])|set(b[1])),i,j) for i,a in enumerate(T) for j,b in enumerate(T[:i]) if set(a[1])&set(b[1])]; _,_,i,j=min(c); (x,p),(y,q)=T[i],T[j]; both=[l for l in p if l in q]
        z=np.tensordot(x,y,([p.index(l) for l in both],[q.index(l) for l in both])); T=[t for k,t in enumerate(T) if k not in (i,j)]+[(z,[l for l in p if l not in both]+[l for l in q if l not in both])]; big=max(big,z.ndim)
    return float(T[0][0])
dot=pairs(.5*np.eye(4)[[0,2,1,3]]-.25*np.eye(4)); tot=0.; sizes={}; degree={}
for tri in triangles((0,1),range(H)):
    for i,j in ((0,1),(0,2),(1,2)):
        b=(tri[i],tri[j]); K=set(b); used=[]
        for s in b: r=(s[0]%2,s[1]%H,s[2]); degree[r]=degree.get(r,0)+1
        for l in (1,):
            g=[(w,G) for Y in (0,H) for w,G in layer(range(-3,4),Y) if K&set(w)]; used.append(g); K|={s for w,_ in g for s in w}
        assert len({max(s[1] for s in w) for g in used for w,_ in g})<2          # one seam only
        live={s:(s,3) for s in b}; T=[(dot,[live[s] for s in b])]          # from the last layer to the first: label (site, stage) of the leg that is still open
        for stage,g in zip((1,),used):
            for w,G in g:
                keep=[i for i,s in enumerate(w) if s in live]; T.append((acts(G,keep),[live[w[i]] for i in keep]+[(s,stage) for s in w])); live.update({s:(s,stage) for s in w})
        assert set(live)==K
        for k in sorted({owner(s) for s in K}): p=sorted(s for s in K if owner(s)==k); T.append((pairs(dens(k,p)),[live[s] for s in p]))
        v=contract(T); tot+=v; say(b,'%.12f'%v,len(K),'spins; in the densities',[len(k) for k in memo][-2:]); sizes[len(K)]=sizes.get(len(K),0)+1
assert len(degree)==n and set(degree.values())=={4}; say('own code: energy per site %.14f'%(tot/n),'; spins in the cones:',dict(sorted(sizes.items()))); assert abs(tot/n-e)<1e-10; print("they agree")          # the program shifts some densities by a period, which the resets change by about 1e-11
