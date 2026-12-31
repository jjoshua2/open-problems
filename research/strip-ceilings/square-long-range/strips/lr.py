"""Strips joined by a commuting long-range layer U1 = exp(-i sum J_ij Y_i Y_j) (i lower, j upper strip) and an outer layer of rung gates exp(i kappa_x X_i X_j).
Both strips are in the state |S> (turned frame, alternate strips rotated by a staggered quarter turn), so the seam bond is (-ZZ - s_i (YX + XY))/4, s_i = (-1)^(x+a).
Sites near the seam: (x, a), a = 0 the edge row. Everything is real: strings are products of rotations exp(i alpha Y)."""
import torch, math, itertools, numpy as np
torch.set_default_dtype(torch.float64)
P={'I':torch.eye(2,dtype=torch.complex128),'X':torch.tensor([[0,1],[1,0]],dtype=torch.complex128),'Y':torch.tensor([[0,-1j],[1j,0]]),'Z':torch.tensor([[1,0],[0,-1]],dtype=torch.complex128)}
RE={'I':torch.eye(2),'X':P['X'].real,'Z':P['Z'].real,'J':(1j*P['Y']).real}      # J = iY
def kron(*m):
    r=m[0]
    for x in m[1:]: r=torch.kron(r,x)
    return r
def pstr(s): return kron(*[P[c] for c in s])
def s_(x,a): return -1. if (x+a)%2 else 1.
def bond(n,i,j,cx,cy,cz):
    out=0
    for c,k in ((cx,'X'),(cy,'Y'),(cz,'Z')):
        s=['I']*n; s[i]=k; s[j]=k; out=out+c*pstr(s)
    return out/4
def terms(r):
    """(lower sites, upper sites, operator before the rung gates, weight per column of ONE strip side). In-strip bonds count for the lower strip only: the seam is symmetric"""
    out=[]
    s=s_(0,0); h=(-pstr('ZZ')-s*(pstr('YX')+pstr('XY')))/4; out.append(('seam',[(0,0)],[(0,0)],h,.5))
    out.append(('hor0',[(0,0),(1,0)],[(0,0),(1,0)],bond(4,0,1,-1.,1.,-1.),1.))
    if r>=1: out.append(('ver0',[(0,0),(0,1)],[(0,0)],bond(3,0,1,-1.,1.,-1.),1.))
    for a in range(1,r):
        out.append((f'hor{a}',[(0,a),(1,a)],[],bond(2,0,1,-1.,1.,-1.),1.)); out.append((f'ver{a}',[(0,a),(0,a+1)],[],bond(2,0,1,-1.,1.,-1.),1.))
    return out
def dressed(lo,up,h,phi):
    """conjugation by the rung gates; list of (lower string, upper string, coefficient)"""
    n=len(lo)+len(up); G=torch.eye(2**n,dtype=torch.complex128)
    for i,(x,a) in enumerate(lo):
        if a==0 and (x,0) in up:
            st=['I']*n; st[i]='X'; st[len(lo)+up.index((x,0))]='X'; k=phi*s_(x,0); G=(torch.cos(k)*torch.eye(2**n)+1j*torch.sin(k)*pstr(st))@G
    O=G.conj().T@h@G; out=[]
    for s in itertools.product('IXYZ',repeat=n):
        c=torch.trace(pstr(s)@O).real/2**n
        if abs(float(c.detach()))>1e-13: out.append((''.join(s[:len(lo)]),''.join(s[len(lo):]),c))
    return out
class Coupling:
    """theta(dx,a,b) = (-1)^(dx+a+b) theta(dx,b,a), even in dx"""
    def __init__(S,R,r,val=None):
        S.R,S.r=R,r; S.keys=[(d,a,b) for d in range(R+1) for a in range(r) for b in range(a,r) if a!=b or d%2==0]; S.v=torch.zeros(len(S.keys)) if val is None else val; S.ix={k:i for i,k in enumerate(S.keys)}
    def theta(S,d,a,b):
        d=abs(d)
        if d>S.R or a>=S.r or b>=S.r: return None
        if a<=b: k=(d,a,b); sg=1.
        else: k=(d,b,a); sg=-1. if (d+a+b)%2 else 1.
        return sg*S.v[S.ix[k]] if k in S.ix else None
    def J(S,i,j): t=S.theta(j[0]-i[0],i[1],j[1]); return None if t is None else s_(*i)*t
def angles(cp,flips,mine):
    """rotation exp(i alpha Y) on the site `mine` of one strip, caused by flips {site: +-1} on the other"""
    t=0.
    for f,sg in flips:
        j=cp.J(f,mine)
        if j is not None: t=t+2*sg*j
    return t
def energy(expect,cp,phi,r,parts=None):
    """expect(list of requests) -> values; a request is (ops {site: 'X','Z','J','I'}, {site: angle}) for one strip"""
    req=[]; index={}; plan=[]
    def ask(ops,flips):
        """ops: string of Pauli letters on sites, flips on the other strip"""
        k=(tuple(sorted(ops.items())),tuple(sorted(flips)))
        if k not in index: index[k]=len(req); req.append(k)
        return index[k]
    for name,lo,up,h,w in terms(r):
        for sl,su,c in dressed(lo,up,h,phi):
            fl=[(q,p) for q,p in zip(lo,sl) if p in 'XZ']; fu=[(q,p) for q,p in zip(up,su) if p in 'XZ']; dl={q:'Y' for q,p in zip(lo,sl) if p=='Y'}; du={q:'Y' for q,p in zip(up,su) if p=='Y'}
            if (len(fl)==1 and len([p for _,p in fl if p=='X'])%1): continue
            # X = sum_s (s/i) T^s, Z = sum_s T^s, T^s = (Z + i s X)/2
            for ss in itertools.product((1,-1),repeat=len(fl)):
                for tt in itertools.product((1,-1),repeat=len(fu)):
                    co=1.+0j
                    for (q,p),s in zip(fl,ss): co*=(s/1j if p=='X' else 1.)
                    for (q,p),s in zip(fu,tt): co*=(s/1j if p=='X' else 1.)
                    # expand every T^s
                    for zl in itertools.product('ZX',repeat=len(fl)):
                        if (zl.count('X')+len(dl))%2 and not fu: continue
                        for zu in itertools.product('ZX',repeat=len(fu)):
                            cc=co
                            for z,s in zip(zl,ss): cc*=(.5 if z=='Z' else .5j*s)
                            for z,s in zip(zu,tt): cc*=(.5 if z=='Z' else .5j*s)
                            a=ask({**{q:z for (q,_),z in zip(fl,zl)},**dl},[(q,t) for (q,_),t in zip(fu,tt)]); b=ask({**{q:z for (q,_),z in zip(fu,zu)},**du},[(q,s) for (q,_),s in zip(fl,ss)])
                            plan.append((name,w,c,cc,a,b))
    v=expect(req,cp); E=0.; out={}
    for name,w,c,cc,a,b in plan:
        t=w*c*(cc*v[a]*v[b]).real; E=E+t; out[name]=out.get(name,0.)+t
    if parts is not None: parts.update(out)
    return E
