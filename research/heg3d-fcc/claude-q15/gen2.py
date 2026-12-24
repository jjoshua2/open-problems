s=open('heg_q14.py').read().replace('1e-4*np.eye(len(j))','1e-7*np.eye(len(j))')
i=s.index('def halfset'); j=s.index('        # free parameters: cusp fixes')
s=s[:i]+r'''def cell(lat,n,rs):
    """rows = cell vectors (as in the verifier), cubic side, inscribed radius of the Wigner-Seitz cell"""
    v=n*4*np.pi/3*rs**3
    if lat=='sc': a=v**(1/3); return a*np.eye(3),a,a/2
    a=(4*v)**(1/3); return a*np.array([[0,.5,.5],[.5,0,.5],[.5,.5,0]]),a,a/8**.5
def halfset(A,mmax=9):
    """one of each +-G pair, sorted by length (integer coordinates break ties), with |G|^2 rounded within shells"""
    m=np.array([(a,b,c) for a in range(-mmax,mmax+1) for b in range(-mmax,mmax+1) for c in range(-mmax,mmax+1) if (a,b,c)>(0,0,0)]); G=m@(2*np.pi*np.linalg.inv(A).T); u=(abs(np.linalg.det(A))**(1/3)/2/np.pi)**2; e=np.round((G**2).sum(1)*u,9); o=np.lexsort((m[:,2],m[:,1],m[:,0],e)); return G[o],e[o]
def occupied(G,e,ns,pick=None):
    nk=(ns-1)//2; assert ns%2 or ns==0
    if ns==0: return G[:0]
    if e[nk-1]<e[nk]: return G[:nk]
    lo=np.flatnonzero(e<e[nk]); sh=np.flatnonzero(e==e[nk]); assert pick is not None and len(pick)==nk-len(lo),f'open shell: choose {nk-len(lo)} of {len(sh)} pairs'; return G[np.r_[lo,sh[list(pick)]]]
class Gas:
    """Raw coefficient vector c: u same[9], u opp[9] (basis (x-1)^3 x^k), pc[S], ps[S], T upper triangle[36], eta same[8], eta opp[8]."""
    def __init__(s,n,rs,ns=8,kapL=4.05,lat='fcc',pick=(None,None),cap=2.):
        s.cap=cap; lib.setcap(D(cap))
        s.nu,s.nd=(n//2,n//2) if np.ndim(n)==0 else n; n=s.n=s.nu+s.nd; s.rs,s.ns,s.lat=rs,ns,lat; s.A,s.L,s.Lc=cell(lat,n,rs); s.Ai=np.ascontiguousarray(np.linalg.inv(s.A)); G,e=halfset(s.A); s.pick=pick
        s.ks=[np.ascontiguousarray(occupied(G,e,m,p)) for m,p in zip((s.nu,s.nd),pick)]; sh=np.unique(e)[:ns]; s.gl=np.sqrt(sh)*2*np.pi/abs(np.linalg.det(s.A))**(1/3); keep=np.isin(e,sh); s.G=np.ascontiguousarray(G[keep]); s.sh=np.searchsorted(sh,e[keep]).astype(np.int32)
        lib.setup(s.nu,s.nd,P(s.A),P(s.Ai),int(lat=='fcc'),D(s.L),D(s.Lc),ns,len(s.G),P(s.G),P(s.sh),len(s.ks[0]),P(s.ks[0]),len(s.ks[1]),P(s.ks[1]),D(kapL/s.Lc)); s.nf=lib.nfeat()
        o=np.cumsum([0,KU,KU,ns,ns,NT,KE,KE]); s.sl=dict(zip(('up','ua','pc','ps','T','ep','ea'),[slice(a,b) for a,b in zip(o,o[1:])])); assert o[-1]==s.nf
'''+s[j:]
def R(a,b):
    global s
    assert s.count(a)==1,(s.count(a),a); s=s.replace(a,b)
R("s.B=np.array(cols).T; s.lab=np.array(lab)","s.B=np.array(cols).T; s.lab=np.array(lab)\n        if s.nd==0: ok=np.array([l not in ('ua','ea','ps') and (l!='T' or not s.B[s.sl['T'],i][(IU[0]>=4)|(IU[1]>=4)].any()) for i,l in enumerate(s.lab)]); s.B=s.B[:,ok]; s.lab=s.lab[ok]; s.c0[KU+1]=0")
R("return np.array([((c[r.permutation(q**3)[:s.n]]+r.uniform(-.3,.3,(s.n,3)))/q*s.L).ravel() for _ in range(W)])","return np.array([((c[r.permutation(q**3)[:s.n]]+r.uniform(-.3,.3,(s.n,3)))/q@s.A).ravel() for _ in range(W)])\n    def uniform(s,W,seed): return (np.random.default_rng(seed).uniform(size=(W,s.n,3))@s.A).reshape(W,-1)")
i=s.index("    def carry("); j=s.index("def warm("); s=s[:i]+s[j:]
i=s.index("def transfer("); s=s[:i]+r'''def lc_of(z):
    if 'lc' in z: return float(z['lc'])
    n0,rs0=int(z['n']),float(z['rs']); return cell('sc',n0,rs0)[2]          # files of the Q-14 cubes
def transfer(g,f,power=.5):
    """start from an optimized file of another size, cell or density: functions keep their shape in r/rs, the Jastrow part scales as rs^power"""
    z=np.load(f); n0,rs0=int(z['n']),float(z['rs']); l0=lc_of(z); ns=(len(z['c'])-2*KU-NT-2*KE)//2; c=z['c']; K=[KU,KU,ns,ns,NT,KE,KE]; o=np.cumsum([0]+K); part=dict(zip(('up','ua','pc','ps','T','ep','ea'),[c[a:b] for a,b in zip(o,o[1:])])); th=np.zeros(g.B.shape[1]); sc=g.rs/rs0; am=sc**power
    if 'nu' in z and (int(z['nu']),int(z['nd']))==(g.nu,g.nd) and abs(sc-1)<1e-9 and ns==g.ns:   # same cell and density
        q=np.r_[am*part['up'],am*part['ua'],am*part['pc'],am*part['ps'],am*part['T']/sc**2,part['ep'],part['ea']]; q[1]=g.c0[1]+3*q[0]; q[KU+1]=g.c0[KU+1]+3*q[KU]; return np.linalg.lstsq(g.B,q-g.c0,rcond=None)[0]
    for sp in ('up','ua','ep','ea'):
        if not (g.lab==sp).any(): continue
        w=part[sp]; a=am if sp[0]=='u' else 1.; j,v=g.fit(lambda r:a*np.where(r/sc<l0,(np.minimum(r/sc/l0,1)-1)**3*np.polyval(w[::-1],np.minimum(r/sc/l0,1)),0),sp,None); th[j]=v
    if 'gl' in z: gl=z['gl']
    else: v=(n0*4*np.pi/3)**(1/3)*rs0; e=np.unique([a*a+b*b+c_*c_ for a in range(5) for b in range(5) for c_ in range(5)])[1:ns+1]; gl=2*np.pi*np.sqrt(e)/v
    for sp in ('pc','ps'):
        if (g.lab==sp).any(): th[g.lab==sp]=am*np.interp(g.gl*sc,gl,part[sp])*n0/g.n
    x=np.linspace(.01,1,300); B=((x-1)**3)[:,None]*x[:,None]**np.arange(4); y=np.minimum(x*g.Lc/sc/l0,1); O=((y-1)**3)[:,None]*y[:,None]**np.arange(4); A=np.linalg.lstsq(B*x[:,None],O*x[:,None],rcond=None)[0].T; A=np.kron(np.eye(2),A)
    T=np.zeros((8,8)); T[IU]=part['T']; T=T+np.triu(T,1).T; T=am*A.T@T@A/sc**2; q=T[IU]; Bt=g.B[g.sl['T']][:,g.lab=='T']; th[g.lab=='T']=Bt.T@q
    return th
'''
open('heg.py','w').write(s)
