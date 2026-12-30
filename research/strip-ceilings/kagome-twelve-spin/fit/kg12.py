"""twelve-spin gates: the two bow ties of a block and the two sites C(1,h-1), C(0,h+1) that close triangles on either side; everything in sectors of S^z"""
from kg import *; import kg
UP=np.array([bin(i).count('1') for i in range(4096)]); SEC=[torch.tensor(np.flatnonzero(UP==k)) for k in range(13)]
c1=np.array([0,1,-1,0]); CH=np.zeros(1,int)
for _ in range(6): CH=(CH[:,None]+c1).ravel()
CS={q:torch.tensor(np.flatnonzero(CH==q)) for q in range(-6,7)}
IDX=supop(torch.arange(4096*4096).reshape(4096,4096),6,6)      # where the entries of the operator go
ROW,COL_=IDX//4096,IDX%4096
class Seam12(Seam):
    def __init__(S,H=4):
        lat=S.lat=Kagome(H); n=S.n=lat.n; S.H=H; low=[(0,H-1,0),(0,H-1,1),(1,H-1,0),(1,H-1,1),(1,H-1,2),(1,H-2,2)]; up=[(0,H,0),(-1,H,1),(1,H,0),(0,H,1),(0,H-1,2),(0,H,2)]; w=lat.where; key=lambda s:w(s)[1]
        old=Seam(H,0).sites; low.sort(key=key); up.sort(key=key); S.sites=low+up; S.N=12; blk={lat.shift(s,b):(b,i) for b in (-1,0,1) for i,s in enumerate(S.sites)}; S.oldpos=[S.sites.index(s) for s in old]
        S.inb,S.cross,S.inner,S.plain=[],[],[],{}
        for a,b in lat.bonds():
            hit=None
            for t in (0,H):
                for q in (0,1,-1):
                    u,v=[(s[0]+2*q,s[1]+t,s[2]) for s in (a,b)]
                    if blk.get(u,(9,))[0]==0: hit=(u,v); break
                    if blk.get(v,(9,))[0]==0: hit=(v,u); break
                if hit: break
            if not hit:
                (k1,p1),(k2,p2)=w(a),w(b); assert k1==k2; p,q=sorted((p1,p2)); m=p//n*n; S.plain[p-m,q-m]=1.; continue
            u,v=hit; i=blk[u][1]
            if v in blk: bv,j=blk[v]; (S.inb.append((i,j)) if bv==0 else S.cross.append((i,j) if bv>0 else (j,i)))
            else: S.inner.append((i,v))
        res={(s[0]%2,s[1]%H,s[2]) for s in S.sites}; 
        for i,v in S.inner: assert (v[0]%2,v[1]%H,v[2]) not in res,('two seams',i,v)
        assert len(S.inb)+len(S.cross)+len(S.inner)+len(S.plain)==12*H
        lo=[key(s) for s in low]; u_=[key(s) for s in up]; S.keys={'l':lo+[p+n for p in lo],'u':u_+[p+n for p in u_]}
        for i,v in S.inner: S.keys['i',i,v]=(lo if i<6 else u_)+[w(v)[1]]
        nm=lambda v:[p-min(v)//n*n for p in v]; S.keys={k:nm(v) for k,v in S.keys.items()}; S.sorted={k:tuple(sorted(v)) for k,v in S.keys.items()}; S.perm={k:[S.sorted[k].index(p) for p in v] for k,v in S.keys.items()}
        z=[zdiag(12,k) for k in range(12)]; S.z=z; S.hz=sum(3*z[i]*z[j] for i,j in S.inb)
    def dens(S,E,dt=torch.float32):
        O={}; t=torch.ones(1,dtype=T64)
        for _ in range(6): t=torch.outer(t,TR_).reshape(-1)
        for q in S.keys:
            X=mf.density(E[q],S.ops[q],len(S.keys[q])).permute(S.perm[q])
            if q in ('l','u'): X=X.reshape(4096,4096); O[q]=X.to(dt); O[q+'1']=(X@t).to(dt)
            else: O[q]=(X.reshape(4096,4)@SZ4).to(dt)
        return O
    def start(S,G10):
        G=torch.kron(G10.contiguous(),torch.eye(4,dtype=T64)).reshape([2]*24); od=S.oldpos+[i for i in range(12) if i not in S.oldpos]; inv=[od.index(i) for i in range(12)]; G=G.permute(*inv,*[12+i for i in inv]).reshape(4096,4096); return [G[s][:,s] for s in SEC]
    def op(S,G,d):
        """dressed diagonal operator as a matrix [lower legs ; upper legs]"""
        X=torch.zeros(4096*4096,dtype=G[0].dtype)
        F=torch.cat([(g.T@(d[s].to(g.dtype)[:,None]*g)).reshape(-1) for g,s in zip(G,SEC)]); return X.index_put((FL,),F)[IDX.reshape(-1)].reshape(4096,4096)
    def energy(S,O,G):
        e=O['l1']@S.op(G,S.hz)@O['u1']; Z={}
        def X(i):
            if i not in Z: Z[i]=S.op(G,S.z[i])
            return Z[i]
        for i,v in S.inner: e=e+3*(O['i',i,v]@X(i)@O['u1'] if i<6 else O['l1']@X(i)@O['i',i,v])
        for i,j in S.cross:
            for q,s in CS.items():
                r=CS[-q]; e=e+3*((O['l'][r][:,s].T@X(i)[r][:,s]@O['u'][s][:,r])*X(j)[s][:,r]).sum()
        return e
FL=torch.cat([(s[:,None]*4096+s).reshape(-1) for s in SEC])
TS12=total_spin(12); ND12=[v.shape[2] for _,v in TS12]
VK=[]      # per S^z sector: [(index of J, V of that M)]
for k,s in enumerate(SEC): VK.append([(j,v[(J-(12-2*k))//2][s]) for j,(J,v) in enumerate(TS12) if J>=abs(12-2*k)])
def sectors(R):
    out=[]
    for l in VK: W=torch.cat([v@R[j] for j,v in l],1); out.append(W@torch.cat([v for _,v in l],1).T)
    return out
