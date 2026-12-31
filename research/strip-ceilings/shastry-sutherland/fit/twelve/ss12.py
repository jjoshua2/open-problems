"""Shastry-Sutherland strips joined by one twelve-spin gate per two columns: three rows of either strip"""
import sys; sys.path.insert(0,'/home/user/k10'); from kg12 import *; import kg12; from sslat import SSL
class Seam12S(Seam12):
    def __init__(S,H=8,g=.6792,o=0,sites=None):
        lat=S.lat=SSL(H); n=S.n=lat.n; S.H=H; S.g=g; w=lat.where; key=lambda s:w(s)[1]; sh=lambda s,b:(s[0]+2*b,)+tuple(s[1:])
        low=[(o+x,y,0) for x in (0,1) for y in range(H-3,H)]; up=[(o+x,y,0) for x in (0,1) for y in range(H,H+3)]
        if sites: low,up=sites
        low.sort(key=key); up.sort(key=key); assert all(w(s)[0]==0 for s in low) and all(w(s)[0]==1 for s in up) and len(low)==len(up)==6
        S.sites=low+up; S.N=12; blk={sh(s,b):(b,i) for b in (-1,0,1) for i,s in enumerate(S.sites)}; S.inb,S.cross,S.inner,S.plain=[],[],[],{}
        for a,b,t_ in lat.wbonds():
            c=g if t_=='g' else 1.; hit=None
            for t in (0,H):
                for q in (0,1,-1):
                    u,v=[(s[0]+2*q,s[1]+t,0) for s in (a,b)]
                    if blk.get(u,(9,))[0]==0: hit=(u,v); break
                    if blk.get(v,(9,))[0]==0: hit=(v,u); break
                if hit: break
            if not hit:
                (k1,p1),(k2,p2)=w(a),w(b); assert k1==k2; p,q=sorted((p1,p2)); m=p//n*n; S.plain[p-m,q-m]=c; continue
            u,v=hit; i=blk[u][1]
            if v in blk: bv,j=blk[v]; (S.inb.append((i,j,c)) if bv==0 else S.cross.append((i,j,c) if bv>0 else (j,i,c)))
            else: S.inner.append((i,v,c))
        res={(s[0]%2,s[1]%H) for s in S.sites}; assert len(res)==12
        for i,v,c in S.inner: assert (v[0]%2,v[1]%H) not in res,('two seams',i,v)
        assert len(S.inb)+len(S.cross)+len(S.inner)+len(S.plain)==5*H
        lo=[key(s) for s in low]; u_=[key(s) for s in up]; S.keys={'l':lo+[p+n for p in lo],'u':u_+[p+n for p in u_]}
        for i,v,c in S.inner: assert w(v)[0]==(0 if i<6 else 1); S.keys['i',i,v]=(lo if i<6 else u_)+[w(v)[1]]
        nm=lambda v:[p-min(v)//n*n for p in v]; S.keys={k:nm(v) for k,v in S.keys.items()}; S.sorted={k:tuple(sorted(v)) for k,v in S.keys.items()}; S.perm={k:[S.sorted[k].index(p) for p in v] for k,v in S.keys.items()}
        z=[zdiag(12,k) for k in range(12)]; S.z=z; S.hz=sum(3*c*z[i]*z[j] for i,j,c in S.inb)
    def values(S,AL,dt=np.float32):
        E=Seam12.values(S,AL,dt); P=mf.Paths(AL,dt); S.pl=0.
        for (p,q),c in S.plain.items(): v,pL,pR=P.values((p,q)); X=mf.density({h:torch.tensor(np.asarray(x,np.float64)) for h,x in v.items()},mf.operators(pL,pR,1,1),2); S.pl+=c*float((X*SS.reshape(4,4)).sum())
        return E
    def energy(S,O,G):
        e=O['l1']@S.op(G,S.hz)@O['u1']; Z={}
        def X(i):
            if i not in Z: Z[i]=S.op(G,S.z[i])
            return Z[i]
        for i,v,c in S.inner: e=e+3*c*(O['i',i,v]@X(i)@O['u1'] if i<6 else O['l1']@X(i)@O['i',i,v])
        for i,j,c in S.cross:
            for q,s in CS.items():
                r=CS[-q]; e=e+3*c*((O['l'][r][:,s].T@X(i)[r][:,s]@O['u'][s][:,r])*X(j)[s][:,r]).sum()
        return e
def rand_start(s=1e-2,seed=0):
    g=torch.Generator().manual_seed(seed); R=[]
    for m in ND12: a=s*torch.randn(m,m,dtype=T64,generator=g); R.append(torch.linalg.matrix_exp(a-a.T))
    return [x.to(torch.float32) for x in sectors(R)]
