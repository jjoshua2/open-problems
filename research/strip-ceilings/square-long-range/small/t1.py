from toy import *; torch.set_num_threads(1)
h,L=int(sys.argv[1]),int(sys.argv[2]); T=Toy(h,L); t=time.time(); ex=T.exact(); print('h',h,'L',L,'exact',ex/(2*h*L),f'{time.time()-t:.0f}s',flush=True); d=2**T.n; u1=len(sys.argv)>4 and sys.argv[4]=='u1'
keep=T.neu if u1 else T.par; m=int(keep.sum()); base=torch.zeros(d); 
TR=len(sys.argv)>7
if TR:
    b=((1-T.sgn)/2).long(); pw=2**torch.arange(T.n-1,-1,-1); perm=[]
    for q in range(T.n): xx,yy=divmod(q,h); perm.append(((xx+1)%L)*h+yy)
    TIX=(b[:,perm]*pw).sum(1)
def tavg(a):
    if not TR: return a
    s=a; t=a
    for _ in range(L-1): t=t[TIX]; s=s+t
    return s
def strips(x):
    a=tavg(torch.zeros(d).masked_scatter(keep,x[:m])); b=tavg(torch.zeros(d).masked_scatter(keep,x[m:2*m])); return a/a.norm(),b/b.norm()
def strips_old(x): a=torch.zeros(d).masked_scatter(keep,x[:m]); b=torch.zeros(d).masked_scatter(keep,x[m:2*m]); return a/a.norm(),b/b.norm()
def full(keys): return keys
K=lambda R,r:[(dd,a,b) for dd in range(R+1) for a in range(r) for b in range(r)]
def cols(psi,v,n):
    g=gate(v,n); k=n//2
    for x in range(L): psi=T.ap(psi,g,[T.q(x,y) for y in range(h-k,h+k)])
    return psi
def plaq(psi,v,s):
    g=gate(v,4)
    for x in range(s,L,2): psi=T.ap(psi,g,[T.q(x,h-1),T.q((x+1)%L,h-1),T.q(x,h),T.q((x+1)%L,h)])
    return psi
def hor(psi,v,s):
    g=gate(v[:2],2); u=gate(v[2:],2)
    for x in range(s,L,2): psi=T.ap(psi,g,[T.q(x,h-1),T.q((x+1)%L,h-1)]); psi=T.ap(psi,u,[T.q(x,h),T.q((x+1)%L,h)])
    return psi
def ver(psi,v):
    g=gate(v[:2],2); u=gate(v[2:],2)
    for x in range(L): psi=T.ap(psi,g,[T.q(x,h-2),T.q(x,h-1)]); psi=T.ap(psi,u,[T.q(x,h+1),T.q(x,h)])
    return psi
G2,G4=2,len(even_gens(4)[1])
def ansatz(name):
    """list of (kind, args, number of parameters), innermost first"""
    lay=[]
    for w in name.split('+'):
        if w=='rung': lay.append(('col',2,2))
        elif w=='col4': lay.append(('col',4,G4))
        elif w=='h0': lay.append(('hor',0,4))
        elif w=='h1': lay.append(('hor',1,4))
        elif w=='v': lay.append(('ver',0,4))
        elif w=='p0': lay.append(('plaq',0,G4))
        elif w=='p1': lay.append(('plaq',1,G4))
        elif w[0]=='U' or w[0]=='V': R,r=int(w[1]),int(w[2]); lay.append((w[0],K(R,r),len(K(R,r))))
    return lay
first=torch.zeros(d); first[0]=1.; rng=torch.Generator().manual_seed(1); s0=(first+.02*torch.randn(d,generator=rng))[keep]; xs=torch.cat([s0,s0]); store={}
for name in sys.argv[3].split(','):
    lay=ansatz(name); np_=sum(l[2] for l in lay)
    def f(x):
        a,b=strips(x); psi=torch.outer(a,b); i=2*m
        for kind,arg,k in lay:
            v=x[i:i+k]; i+=k
            if kind=='col': psi=cols(psi,v,arg)
            elif kind=='plaq': psi=plaq(psi,v,arg)
            elif kind=='hor': psi=hor(psi,v,arg)
            elif kind=='ver': psi=ver(psi,v)
            else: psi=T.long(psi,theta_matrix(T,v,arg),flip=kind=='V')
        return T.energy(psi)/(2*h*L)
    t=time.time(); g=torch.Generator().manual_seed(3); x0=torch.cat([xs,.03*torch.randn(np_,generator=g)]); x,e,c=minimise(f,x0,int(sys.argv[5]) if len(sys.argv)>5 else 150); PR=[round(float(q),3) for q in x[2*m:]] if len(sys.argv)>6 else ''; print(f'{name:18s} params {np_:4d} e {e:.6f} loss per column of the seam {(e-ex/(2*h*L))*2*h:.5f}  evals {c} {time.time()-t:.0f}s {PR}',flush=True); xs=x[:2*m]
