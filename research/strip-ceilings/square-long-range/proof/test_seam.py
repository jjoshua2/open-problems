"""seam energy and inner bonds against state vectors of small finite strips: python test_seam.py run.py [numbers of the cases, all when left out]"""
import sys,importlib.util,itertools,numpy as np,math
sp=importlib.util.spec_from_file_location('prog',sys.argv[1]); P=importlib.util.module_from_spec(sp); sp.loader.exec_module(P)
P.say=lambda *a:None; P.RESET=0.; J=np.array([[0.,1],[-1,0]]); X=np.array([[0.,1],[1,0]]); Z=np.diag([1.,-1]); rng=np.random.default_rng(5)
def rotate(t,k,m): return np.moveaxis(np.tensordot(m,t,(1,k)),0,k)
class Vector:
    """finite strip: spins on the listed sites (x,a) only, a random real state that conserves the staggered charge"""
    def __init__(S,sites,H,seed):
        S.sites=sites; S.H=H; r=np.random.default_rng(seed); n=len(sites); q=sum((np.arange(2**n)>>(n-1-i)&1)*2*P.sgn(*s)-P.sgn(*s) for i,s in enumerate(sites)); v=r.normal(size=2**n)*np.exp(-.8*np.array([bin(i).count('1') for i in range(2**n)]))*(q==q[0]); S.v=(v/np.linalg.norm(v)).reshape([2]*n)      # near 'all up', charge of 'all up'
class Fake(P.Edge):
    def __init__(S,st,cp,name): S.st,S.cp=st,cp; S.done=0; S.row=(lambda a: a) if name=='b' else (lambda a: st.H-1-a); S.name=name; far=getattr(st,'far',None); S.v=st.v if name==st.name or far is None else far.v; S.sites=st.sites if name==st.name else [(s[0],st.H-1-s[1]) for s in st.sites] if far is None else far.sites
    def strings(S,opens,flips,pats,chunk=9):
        out={}; psi=S.v; n=len(opens); ax=[S.sites.index(o) for o in opens]; rest=[i for i in range(psi.ndim) if i not in ax]; w=[k for k in rest if any(S.cp.J(f,S.sites[k]) for f in flips)]; Jt=np.array([[S.cp.J(f,S.sites[k]) for f in flips] for k in w]).reshape(len(w),len(flips)); keys=[]
        for p in pats:
            al=-2*(Jt@p) if len(w) else np.zeros(0); key=tuple(al); keys.append(key)
            if key in out: continue
            t=psi
            for k,a in zip(w,al): t=rotate(t,k,math.cos(a)*np.eye(2)+math.sin(a)*J)
            out[key]=np.transpose(t,ax+rest).reshape(2**n,-1)@np.transpose(psi,ax+rest).reshape(2**n,-1).T
        return np.array([out[k] for k in keys]),0.
def layer(psi,first,second,theta):
    """exp(-i sum theta_ij X_i Y_j): real, X on the qubits `first`, Y on `second`"""
    for i in first:
        for j in second:
            t=theta(i,j)
            if t: psi=math.cos(t)*psi-math.sin(t)*rotate(rotate(psi,i,X),j,J)      # -i X Y = -X (iY)
    return psi
def four(psi,g,q):
    w=list(q); rest=[i for i in range(psi.ndim) if i not in w]; t=np.tensordot(g.reshape([2]*8),psi,(list(range(4,8)),w)); return np.transpose(t,[(w+rest).index(i) for i in range(psi.ndim)])
def bond(psi,i,j):
    v=lambda a,b: float(np.vdot(psi,rotate(rotate(psi,i,a),j,b))); return (-v(X,X)-v(J,J)-v(Z,Z))/4      # Y Y' = -J J'
def table(R,r): return [[d,a,b,float(rng.normal()*.3)] for d in range(R+1) for a in range(r) for b in range(a,r) if a!=b or d%2==0]
def theta(cp,i,j): return P.sgn(*i)*cp.J(i,j)
P.Edge=Fake
def seam_case(R,r,xs,extra,H=8,beyond=None):
    """the program's seam sum against the same bonds in the state vector of two strips, or of four when `beyond` lists the sites of the strips beyond their other edges"""
    sites=[(x,0) for x in xs]+([(x,a) for x in extra for a in range(1,max(2,r))] if beyond is None else extra); st=Vector(sites,H,1); st.name='b'; cp,cq=[P.Couplings(table(R,r)) for _ in range(2)]; g=[P.orthogonal(P.expm(rng.normal(size=56)*.2)) for _ in range(2)]
    st.far=Vector(beyond,H,4) if beyond else None; e,_=P.seam(st,{'t':cq,'b':cp},'b',g); n=len(sites); psi=np.multiply.outer(st.v,st.v); th=lambda i,j: theta(cp,sites[i],sites[j-n]); psi=layer(psi,range(n),range(n,2*n),th)
    if beyond:      # strip 1 has X in both layers, strip 2 has Y in both
        m=len(beyond); psi=np.multiply.outer(np.multiply.outer(psi,st.far.v),st.far.v); w=[(x,H-1-a) for x,a in sites]
        psi=layer(psi,range(n),range(2*n,2*n+m),lambda i,j: theta(cq,w[i],beyond[j-2*n])); psi=layer(psi,range(2*n+m,2*n+2*m),range(n,2*n),lambda i,j: theta(cq,beyond[i-2*n-m],w[j-n]))
    else: assert r<=H-2
    q=lambda x: [sites.index((x,0)),sites.index((x+1,0)),n+sites.index((x,0)),n+sites.index((x+1,0))]
    for x in (0,2,4): psi=four(psi,g[0][0],q(x))
    for x in (1,3): psi=four(psi,g[1][0],q(x))
    f=0.; k=lambda x,a=0: sites.index((x,a))
    for s in (0,n):
        f+=bond(psi,s+k(1),s+k(2))+bond(psi,s+k(2),s+k(3))+sum(bond(psi,s+k(x),s+k(x,1)) for x in (1,2))
    f+=bond(psi,k(1),n+k(1))+bond(psi,k(2),n+k(2)); print(f'two strips of {n} spins, {len(beyond or [])} beyond each, R={R}, r={r}: program {e:.13f}, state vector {f:.13f}, difference {e-f:.1e}'); return abs(e-f)
def inner_case(R,r):
    """a bond off the edge rows with a strip beyond either edge. The three strips are different states here: the middle one has only the bond"""
    H=4; m=Vector([(0,1),(1,1)] if R%2 else [(0,1),(0,2)],H,2); m.name='b'; o=Vector([(x,a) for x in range(-1,3) for a in range(2)],H,3); o.name='b'; cp={k:P.Couplings(table(R,r)) for k in 'tb'}; i,j=m.sites
    E=Fake(m,cp['b'],'b'); q=E.strings([i,j],[],np.zeros((1,0),int))[0][0]; f=1.
    for k in 'tb':
        G=Fake(o,cp[k],'b'); w=[(x,H-1-b if k=='t' else b) for x,b in (i,j)]; f*=float(G.strings([],w,np.array([[1,-1]]))[0][0,0,0])
    stay=-np.kron(J,J); flip=np.kron(X,X)+np.kron(Z,Z); e=(float((q*stay).sum())-f*float((q*flip).sum()))/4
    # middle strip: X in both layers, or Y in both layers
    out=[]
    for middle_first in (True,False):
        psi=np.multiply.outer(np.multiply.outer(m.v,o.v),o.v); n=len(o.sites)
        for z,k in ((2,'t'),(2+n,'b')):
            s=[(x,H-1-b if k=='t' else b) for x,b in (i,j)]
            psi=layer(psi,(0,1),range(z,z+n),lambda a,b: theta(cp[k],s[a],o.sites[b-z])) if middle_first else layer(psi,range(z,z+n),(0,1),lambda a,b: theta(cp[k],o.sites[a-z],s[b]))
        out.append(bond(psi,0,1)-e)
    print(f'inner bond {i}-{j} between two strips of {n} spins: formula {e:.13f}, differences {out[0]:.1e} {out[1]:.1e}'); return max(map(abs,out))
only=sys.argv[2:]; cases=[lambda:seam_case(1,1,range(-1,7),(1,2)),lambda:seam_case(2,1,range(-1,7),(1,2)),lambda:seam_case(1,2,range(0,6),(0,1,2,3)),lambda:seam_case(3,2,range(0,6),(1,2,3)),lambda:seam_case(2,4,range(0,6),[(1,1),(2,1)],4,[(2,0),(3,0),(1,1)]),lambda:seam_case(3,4,range(0,6),[(1,1),(2,1),(2,3)],4,[(2,0),(1,2)]),lambda:inner_case(1,3),lambda:inner_case(2,4)]
w=[f() for k,f in enumerate(cases) if not only or str(k) in only]
print('largest difference %.1e'%max(w)); assert max(w)<1e-12
