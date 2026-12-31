# 27 electrons alike in the bcc cell: choice of 8 of the 24 waves of the last shell. VMC of det[exp(i k.X)] exp(U), energies by the verifier's own local energy (v1.14.3)
# python fill.py RS FILL(best|lex|sym) OUT [STEPS] [SAMPLES] [bf]
import sys,json,time,itertools,random,numpy as np,jax,jax.numpy as jnp; jax.config.update('jax_enable_x64',True)
sys.path[:0]=['/home/claude/ext-verifier']; from qrec_verify import continuum as C
rs=float(sys.argv[1]); fill=sys.argv[2]; out=sys.argv[3]; steps=int(sys.argv[4]) if len(sys.argv)>4 else 12; ns=int(sys.argv[5]) if len(sys.argv)>5 else 16384; bf='bf' in sys.argv
I=dict(model='HEG3D',lattice='bcc',n_sites=27,boundary='P',params=dict(N_up=27,N_dn=0,rs=int(rs) if rs==int(rs) else rs,twist='Gamma'),instance_id=f'HEG3D/bcc_27_P_27_0_{sys.argv[1]}',rows=[])
ce=C.cell_from_instance(I); ew=C.Ewald.build(ce.A); A=np.asarray(ce.A); Bm=2*np.pi*np.linalg.inv(A).T; N=27
n=np.array(list(itertools.product(range(-6,7),repeat=3))); G=n@Bm; g2=(G**2).sum(1); o=np.lexsort((*np.round(G.T,9),np.round(g2,9))); G,g2=G[o],g2[o]; u=g2[1]/2; q=np.round(g2/u).astype(int)  # |G|^2 in units where the shells are 0,2,4,6
assert (q[:19]<=4).all() and (q[19:43]==6).all(); core,sh=np.arange(19),np.arange(19,43)
def W(a,b): d=((G[a][:,None]-G[b][None])**2).sum(-1)/u; return np.where(d>1e-6,1/np.where(d>1e-6,d,1),0)
S,Cc=W(sh,sh),W(sh,core).sum(1); f=lambda x:S[np.ix_(x,x)].sum()+2*Cc[x].sum()
def search(r=40):
    random.seed(3); b=None
    for _ in range(r):
        x=random.sample(range(24),8); imp=True
        while imp:
            imp=False
            for i in range(8):
                for j in range(24):
                    if j not in x:
                        y=x[:]; y[i]=j
                        if f(y)>f(x)+1e-12: x=y; imp=True
        if b is None or f(x)>f(b)+1e-12: b=x
    return sorted(b)
def sym(): # best choice made of pairs k, -k (total momentum 0)
    P=[(i,j) for i in range(24) for j in range(i) if np.abs(G[sh[i]]+G[sh[j]]).max()<1e-9]; return sorted(max((sum(c,()) for c in itertools.combinations(P,4)),key=lambda x:f(list(x))))
x={'best':search,'lex':lambda:list(range(8)),'sym':sym}[fill](); K=G[np.r_[core,sh[list(x)]]]; vol=abs(np.linalg.det(A)); ex=-2*np.pi/(vol*N)/u*f(list(x)); print(fill,list(x),'momentum/unit',np.round(K.sum(0)/np.sqrt(u),2),'shell exchange %.1f uHa'%(ex*1e6),flush=True)
wv=[[int(a) for a in n[o][sh[i]]] for i in x]; Kj=jnp.asarray(K); nsh=8; shells=sorted(set(q))[1:1+nsh]; Gs=[G[(q==s)&((G@np.array([1,1e-3,1e-6]))>0)] for s in shells]; GG=jnp.asarray(np.concatenate(Gs)); gi=np.repeat(np.arange(nsh),[len(g) for g in Gs]); M=jnp.asarray(np.eye(nsh)[gi]); iu=np.triu_indices(N,1); Lw=.5*np.sqrt(np.min(((n[np.any(n!=0,1)]@A)**2).sum(1))); nr=5
Ai=np.linalg.inv(A); off=jnp.asarray(np.array(list(itertools.product((-1,0,1),repeat=3)))@A)
def pairs(x):
    d=x[iu[0]]-x[iu[1]]; d=d-jnp.round(d@Ai)@A; e=d[:,None]+off; k=jnp.argmin((e**2).sum(-1),1); d=jnp.take_along_axis(e,k[:,None,None],1)[:,0]; return d
# first radial feature h*(1+3t) has no slope at contact
def cut(r): t=r/Lw; return jnp.where(t<1,(1-t)**3,0.)
def feat(x): # sum over pairs: shells of plane waves, radial polynomials (r^2.. so the contact slope 1/4 stays)
    ph=x@GG.T; c,s=jnp.cos(ph).sum(0),jnp.sin(ph).sum(0); d=pairs(x); r=jnp.sqrt((d**2).sum(-1)); t=r/Lw; h=cut(r); a=jnp.stack([(h*(1+3*t)).sum()]+[(h*(t**k)).sum() for k in range(2,2+nr)]); base=(.25*r*h).sum()
    return base,jnp.concatenate([(c*c+s*s-N)@M/N,a])
P=nsh+nr+1; B=6 if bf else 0
def logpsi(p,x):
    x=x.reshape(N,3); b,ft=feat(x); X=x
    if bf:
        d=pairs(x); r=jnp.sqrt((d**2).sum(-1)); t=r/Lw; eta=cut(r)*sum(p[P+k]*t**k for k in range(3)); v=eta[:,None]*d; X=x.at[iu[0]].add(v).at[iu[1]].add(-v)
        ph=x@GG.T; c,s=jnp.cos(ph),jnp.sin(ph); cs,ss=c.sum(0),s.sum(0); y=(M[:,:3]@p[P+3:P+6]); X=X+((s*cs-c*ss)*y)@GG/N
    sg,l=jnp.linalg.slogdet(jnp.exp(1j*(X@Kj.T))); return l+jnp.log(sg)+b+ft@p[:P]
class Mdl:
    exported=True
    def apply(s,v,x): return jax.vmap(lambda y:logpsi(v['p'],y))(x)
METH='fwdlap'; eloc=jax.jit(lambda p,x: C.local_energy_parts_fn(Mdl(),{'p':p},ce,ew,METH)(x)); elrr=jax.jit(lambda p,x: C.local_energy_parts_fn(Mdl(),{'p':p},ce,ew,'revrev')(x))
lp=jax.jit(jax.vmap(lambda p,x:logpsi(p,x).real,(None,0)))
@jax.jit
def walk(p,x,key,step):
    l=lp(p,x)
    def one(c,k):
        x,l=c; a,b=jax.random.split(k); y=x+step*jax.random.normal(a,x.shape); m=lp(p,y); ok=jnp.log(jax.random.uniform(b,l.shape))<2*(m-l); return (jnp.where(ok[:,None],y,x),jnp.where(ok,m,l)),ok.mean()
    (x,l),a=jax.lax.scan(one,(x,l),jax.random.split(key,30)); return x,a.mean()
O=jax.jit(jax.vmap(jax.grad(lambda p,x:logpsi(p,x).real),(None,0)))
dO=jax.jit(jax.vmap(lambda p,x:jax.jacfwd(lambda q:jax.jacrev(lambda pp,y:logpsi(pp,y).real,1)(q,x))(p),(None,0)))
def energies(p,X): return np.concatenate([np.real(np.asarray(eloc(p,X[i:i+256])[0])) for i in range(0,len(X),256)])
nc=1024
key=jax.random.PRNGKey({"best":101,"lex":202,"sym":303}[fill]+int(rs*10)); x=jax.random.uniform(key,(nc,3*N))@jnp.kron(jnp.eye(N),jnp.asarray(A)); wp=(3/rs**3)**.5; p=jnp.zeros(P+B).at[nsh].set(-(1/wp)/(2/wp)**.5);  # start from the plasmon value at contact, so that the electrons don't clump
step=.12*rs
def adv(p,x,k,m,step):
    for i in range(m): k,s=jax.random.split(k); x,a=walk(p,x,s,step); step*=float(jnp.exp(a-.4))
    return x,k,step,float(a)
t0=time.time(); print('compile walk',flush=True); x,key,step,a=adv(p,x,key,1,step); print('walk %.1f'%(time.time()-t0),flush=True); t1=time.time(); energies(p,x[:256]); print('energy compile %.1f'%(time.time()-t1),flush=True); t1=time.time(); energies(p,x); print('1024 energies %.1f'%(time.time()-t1),flush=True); x,key,step,a=adv(p,x,key,14,step)
for it in range(steps):
    X=[]; 
    for j in range(4): x,key,step,a=adv(p,x,key,2,step); X.append(x)
    X=jnp.concatenate(X); e=energies(p,X); o=np.asarray(O(p,X)); ec=np.clip(e,np.median(e)-8*e.std(),np.median(e)+8*e.std()); g=2*np.mean((ec-ec.mean())[:,None]*(o-o.mean(0)),0); D=np.concatenate([np.asarray(dO(p,X[i:i+256])) for i in range(0,2048,256)]); D=D.reshape(len(D),3*N,P+B); H=np.einsum('sia,sib->ab',D,D)/len(D)
    d=np.sqrt(np.diag(H)); Hn=H/d[:,None]/d; dp=-np.linalg.solve(Hn+1e-3*np.eye(P+B),g/d)/d; q_=np.sqrt(np.mean((((o-o.mean(0))@dp))**2)); s=min(1,.6/q_); p=p+jnp.asarray(s*dp); print(it,'E/N %.6f +- %.6f var/N %.4f acc %.2f move %.2f scale %.2f %.0fs'%(e.mean()/N,e.std()/N/len(e)**.5,e.var()/N,a,q_,s,time.time()-t0),flush=True)
np.save(out+'.npy',np.asarray(p)); er=np.real(np.asarray(elrr(p,x[:32])[0])); print('forward against reverse Laplacian, 32 rows: largest difference %.1e Ha'%np.abs(er-np.real(np.asarray(eloc(p,x[:32])[0]))).max(),flush=True); x,key,step,a=adv(p,x,key,12,step); E=[]
while len(E)*nc<ns: x,key,step,a=adv(p,x,key,3,step); E.append(energies(p,x))
E=np.array(E)/N; m=E.mean(0); r=dict(rs=rs,fill=fill,waves=wv,energy=float(E.mean()),sigma=float(m.std(ddof=1)/nc**.5),var=float((E*N).var()/N),samples=E.size,bf=bf); json.dump(r,open(out+'.json','w')); print(r,'%.0fs'%(time.time()-t0))
