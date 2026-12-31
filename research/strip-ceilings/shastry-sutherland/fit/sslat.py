"""Shastry-Sutherland strips joined by gates: geometry, seam energy with weights, feedback on the strip. Uses the generic parts of ../kag"""
import sys,os; sys.path.insert(0,'/home/user/kag')
import net as N; from net import *
class SSL:
    """rows y = 0..H-1 of a strip, period two columns, sites (x,y,0). Empty squares have their lower left corner at x+y even; those with x, y even (rows 0-1, 2-3, ..) lie inside strips.
    Dimers: (x,y)-(x+1,y+1) for x even, y odd; (x+1,y)-(x,y+1) for x odd, y even."""
    def __init__(S,H,order=0):
        S.H=H; S.n=2*H; S.loc=[(x,y,0) for x in (0,1) for y in range(H)] if order==0 else [(x,y+d,0) for y in range(0,H,2) for x in (0,1) for d in (0,1)]
        S.idx={s:i for i,s in enumerate(S.loc)}
    def where(S,s): x,y,l=s; p,c=divmod(x,2); k,r=divmod(y,S.H); return k,p*S.n+S.idx[c,r,l]
    def site(S,k,p): q,i=divmod(p,S.n); x,y,l=S.loc[i]; return (x+2*q,y+k*S.H,l)
    def wbonds(S):
        """one period of one strip and its upper seam: 4H square bonds ('g') and H dimers ('1')"""
        out=[]
        for x in (0,1):
            for y in range(S.H):
                out+=[((x,y,0),(x+1,y,0),'g'),((x,y,0),(x,y+1,0),'g')]
                if x==0 and y%2: out.append(((x,y,0),(x+1,y+1,0),'1'))
                if x==1 and y%2==0: out.append(((x+1,y,0),(x,y+1,0),'1'))
        return out
    def bonds(S): return [(a,b) for a,b,_ in S.wbonds()]
class WNet(Net):
    """Net whose bonds carry weights: g for square bonds, one for dimers"""
    def __init__(S,lat,layers,g):
        Net.__init__(S,lat,layers); S.g=g; c=[]; p=[]
        for a,b,w in lat.wbonds():
            t=any((s[0]%2,s[1]+u,s[2]) in S.touched for u in (0,lat.H) for s in (a,b)); (c if t else p).append(w)
        assert len(c)==len(S.cones) and len(p)==len(S.plain); S.cw,S.pw=c,p
    def val(S,w): return S.g if w=='g' else 1.
    def energy(S,O,G,only=None):
        dt=S.dt; sg=[sup(g.to(dt),n) for g,n in zip(G,S.gn)]; e=0; ss=N.SS.to(dt); tr=N.TR.to(dt)
        for c,w in zip(S.cones,S.cw):
            if only and w!=only: continue
            x=[]
            for name,ix in c['terms']: x+=[ss if name=='SS' else tr if name=='TR' else sg[name[1]] if name[0]=='G' else O[name[1]].to(dt),ix]
            e=e+(1. if only else S.val(w))*oe.contract(*x,(),optimize=c['path'],backend='torch')
        return e
    def plain_energy(S,st,only=None):
        n=S.lat.n; e=0
        for (k,p,q),w in zip(S.plain,S.pw):
            if only and w!=only: continue
            m=p//n*n; e+=(1. if only else S.val(w))*float(torch.einsum('ab,ab->',st.rdm([divmod(p-m,n),divmod(q-m,n)]),N.SS))
        return e
    def parts(S,st,O,G): return [(S.plain_energy(st,w)+float(S.energy(O,G,w)))/S.lat.n for w in ('1','g')]
PAIR=(('z','z'),1.),(('+','-'),.5)
def strip_model(lat,g):
    H={}; n=lat.n
    for a,b,w in lat.wbonds():
        (k1,p1),(k2,p2)=lat.where(a),lat.where(b)
        if k1==k2: p,q=sorted((p1,p2)); m=p//n*n; H[((p-m,q-m),PAIR)]=g if w=='g' else 1.
    return H
R2,R4=int(os.environ.get('R2','8')),int(os.environ.get('R4','5'))
def feedback(net,O,G,keep=40,reg=1e-3,keys=None):
    """derivative of the energy with respect to the strip state, as products of one or two S.S"""
    n=net.lat.n; P={k:v.to(net.dt).requires_grad_(True) for k,v in O.items()}; net.energy(P,G).backward(); co={}; wt={}
    def ok(ps):
        s=[net.lat.site(0,p) for p in ps]; r=max((u[0]-v[0])**2+(u[1]-v[1])**2 for u in s for v in s); return r<=(R2 if len(ps)==2 else R4)
    for key,p in P.items():
        if p.grad is None or len(key)<2: continue
        Op=mat(p.grad); Op=(Op+Op.T)/2; rho=mat(O[key]); d=len(rho); e,u=np.linalg.eigh((rho+rho.T)/2); w=(u*np.sqrt(np.clip(e,0,None)+reg/d))@u.T; bs=basis(key,n,ok)
        if not bs: continue
        B=np.stack([w.ravel()]+[(o@w).ravel() for _,o in bs],1); y=(Op@w).ravel(); s=np.linalg.norm(B,axis=0); c=np.linalg.solve((B/s).T@(B/s)+1e-7*np.eye(B.shape[1]),(B/s).T@y)/s
        for (t,_),v,z in zip(bs,c[1:],s[1:]): m=key[t[0][0][0]]//n*n; pos=tuple(key[i]-m for i in t[0][0]); tag=(pos,tuple((w_,c_) for _,w_,c_ in t)); co[tag]=co.get(tag,0)+v; wt[tag]=wt.get(tag,0)+abs(v)*z
    main={}
    for (k,p,q),w in zip(net.plain,net.pw): m=p//n*n; main[((p-m,q-m),PAIR)]=net.val(w)
    top=sorted((t for t in co if t not in main),key=lambda t:-wt[t])[:keep] if keys is None else [t for t in keys if t in co]; feedback.keys=top
    for t in co:
        if t in main: main[t]+=co[t]
    for t in top: main[t]=co[t]
    return main
def layers(name,H):
    a,b=H-1,H; P=[(0,a,0),(1,a,0),(0,b,0),(1,b,0)]; Q=[(1,a,0),(2,a,0),(1,b,0),(2,b,0)]
    P6u=P+[(0,b+1,0),(1,b+1,0)]; P6d=[(0,a-1,0),(1,a-1,0)]+P
    return {'P':[[P]],'Q':[[Q]],'PQ':[[P],[Q]],'QP':[[Q],[P]],'PQP':[[P],[Q],[P]],'QPQ':[[Q],[P],[Q]]}[name]
