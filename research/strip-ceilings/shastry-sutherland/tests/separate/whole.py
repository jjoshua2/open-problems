"""The whole program on a strip whose periods are independent random singlets of 16 spins: every bond of a period of the lattice from its definition, exact by small matrices.
python whole.py SEED ofitted|orandom: own code (0.3 s); pfitted|prandom: the program (30 s). Both print the energy per site"""
import sys,time,json; from own import *; t0=time.time(); seed=int(sys.argv[1]); part=sys.argv[2]; rng=np.random.default_rng(seed); m=load(); say=lambda *a: print(f'{time.time()-t0:6.1f}s',*a,flush=True); g=.6793; n=16; H=8
dims=[{1:1},{0:1,2:1},{1:2,3:1},{0:2,2:2,4:1},{1:3,3:2},{0:3,2:3,4:1},{1:4,3:2},{0:3,2:4,4:1},{1:4,3:3},{0:3,2:4,4:1},{1:4,3:2},{0:3,2:4},{1:3,3:1},{0:2,2:2},{1:2},{0:1}]; AL=random_blocks(rng,dims)
r=np.random.default_rng(seed+50); Q,G=(m.gate(m.GATES[0]),m.gate(m.GATES[1])) if part[1:]=='fitted' else (m.gate(.4*r.standard_normal(len(m.GATES[0]))),m.gate(.4*r.standard_normal(len(m.GATES[1]))))
if part[0]=='p': e,d=m.upper_bound(AL,Q,G,g,say); say('program: energy per site %.14f, error at most %.1e'%(e,d)); save(f'whole_{seed}_{part}',[e,d]); sys.exit()
ch=m.Channel(AL,say); v=np.ones((1,1))
for y in range(n): B=dense(ch.A[y],ch.D[y-1],ch.D[y]); v=np.einsum('ai,sij->asj',v,B).reshape(-1,B.shape[2])
psi=v[:,0].reshape([2]*n); say('norm - 1: %.1e'%(np.vdot(psi,psi)-1))
def red(keep):
    x=np.moveaxis(psi,keep,range(len(keep))).reshape(2**len(keep),-1); return x@x.T          # positions x*8+y in one period
def red_z(keep,p):
    """density of `keep` times S^z of p"""
    x=np.moveaxis(psi,[p]+list(keep),range(len(keep)+1)).reshape(2,2**len(keep),-1); return .5*(x[1]@x[1].T-x[0]@x[0].T)
top=[6,14,7,15]; bot=[0,8,1,9]          # a b c d = (0,0) (1,0) (0,1) (1,1)
rho_top,rho_bot=red(top),red(bot); Zs=lambda k,N: np.array([.5 if s>>(N-1-k)&1 else -.5 for s in range(2**N)])
def AB(O): return O.reshape([2]*16).transpose(0,2,4,6,1,3,5,7,8,10,12,14,9,11,13,15).reshape(16,16,16,16)       # a b c d a' b' c' d' -> [a c a' c', b d b' d' ; ...]
q=Q.reshape(16,16,16,16)         # [b d b' d' out, a c a' c' out ; in, in]
env_left=np.kron(red([14,15]),red([8,9])); env_right=np.kron(red([6,7]),red([0,1]))
def left(O): return np.einsum('xy,pmxa,mBnb,pnyc->aBcb',env_left,q,O,q,optimize=True)       # O[A B ; A' B'], gate from the block on the left
def right(O): return np.einsum('xy,mpbx,AmCn,npdy->AbCd',env_right,q,O,q,optimize=True)
def block(d): return G.T@(d[:,None]*G)
def value(rho,O): return float(np.einsum('ABCD,CDAB->',AB(rho),O,optimize=True))
def spot(s):
    x,y=s; k,r=divmod(y,H); X=x//2; pos=x%2*8+r
    if r>=6: return X,k,k,x%2+2*(r-6),pos
    if r<=1: return X,k,k-1,4+x%2+2*r,pos
    return X,k,None,None,pos
tot=0.; count={}
for p,qq,w in bonds((0,1),range(8)):
    (X1,k1,s1,i1,p1),(X2,k2,s2,i2,p2)=spot(p),spot(qq); c=g if w=='g' else 1.
    if s1 is None and s2 is None:
        assert k1==k2; name='inside a strip'; x=red([p1,p2]) if X1==X2 else None; E=0. if x is None else 3*float(np.diag(x)@(Zs(0,2)*Zs(1,2)))
        if x is None: assert np.abs(np.diag(red([p1]))-.5).max()<1e-12
    elif s1 is not None and s2 is not None:
        assert s1==s2
        if X1==X2: name='inside a block'; E=3*value(np.kron(rho_top,rho_bot),left(right(AB(block(Zs(i1,8)*Zs(i2,8))))))
        else:
            if X1>X2: (X1,i1),(X2,i2)=(X2,i2),(X1,i1)
            assert X2==X1+1; name='between blocks'; O1,O2=left(AB(block(Zs(i1,8)))),right(AB(block(Zs(i2,8)))); R=AB(np.kron(rho_top,rho_bot))
            P1=np.einsum('AbCd,CfAe->bdfe',R,O1,optimize=True); P2=np.einsum('aBcD,hDgB->achg',R,O2,optimize=True)        # [in, in' ; out', out]
            E=3*float(np.einsum('bdfe,achg,egba,fhdc->',P1,P2,q,q,optimize=True))
    else:
        assert k1==k2 and X1==X2; name='next to a block'
        if s1 is None: (s1,i1,p1),(s2,i2,p2)=(s2,i2,p2),(s1,i1,p1)
        rho=np.kron(red_z(top,p2),rho_bot) if i1<4 else np.kron(rho_top,red_z(bot,p2)); E=3*value(rho,left(right(AB(block(Zs(i1,8))))))
    tot+=c*E; a=count.setdefault(name,[0,0.]); a[0]+=1; a[1]+=c*E
say({k:(v[0],round(v[1],12)) for k,v in count.items()}); say('own code: energy per site %.14f'%(tot/16)); save(f'whole_{seed}_{part}',tot/16)
