"""python fit_exact.py DENSITIES.npz GATES(.npz|.pkl) OUT.npz EVALUATIONS [N]: fits f and G on the exact edge densities of a strip state (densities.py).  Only the cut between columns 2 and 3 is compressed, to N
singular values (72 give the energy to 0.000003 at bond dimension 400, 24 are 0.0002 off).  About 1.2 s per evaluation on 4 cores.  OUT.npz is also written as OUT.pkl for make_run.py"""
import os,sys,time,math,pickle
from layout import *; from fit_gates import exmap,pol
class Exact:
    def __init__(S,file,n):
        q=np.load(file); T=lambda x: torch.tensor(np.ascontiguousarray(x)); S.W=int(q['W']); S.bulk=float(q['bulk']); S.MA,S.MB=T(q['M6A']),T(q['M6B']); r=lambda s,x: [T(q['near%s%d%d'%(s,x,p)])/2 for p in (1,2,3)]; S.r=[r('A',x) for x in (1,2,3)]; S.s=[r('B',x) for x in (0,1,2)]
        S.cut=[]
        for s in 'AB': U,d,V=torch.linalg.svd(T(q['wide'+s])); S.cut.append(((U[:,:n]*d[:n].sqrt()).reshape(4,4,4,4,4,n),(d[:n].sqrt()[:,None]*V[:n]).reshape(n,4,4,4,4,4))); print('cut',s,'singular values',['%.1e'%float(d[k]) for k in (0,8,16,24,32,48,64)],'left out %.1e'%float(d[n:].norm()),flush=True)
        k4=lambda *o:torch.kron(torch.kron(torch.kron(o[0],o[1]),o[2]),o[3]); I2=torch.eye(2,dtype=D64); I=torch.eye(16,dtype=D64); s=[[k4(*[o if j==i else I2 for j in range(4)]) for o in SO] for i in range(4)]
        vert=sum(Mv[a,c]*s[i][a]@s[i+1][c] for i in range(3) for a in range(3) for c in range(3)); right=[[sum(Mh[a,c]*s[i][c] for c in range(3))+(sum(Md[a,c]*s[i-1][c] for c in range(3)) if i else 0) for a in range(3)] for i in range(4)]
        K=torch.kron; S.inside=K(vert,I)+K(I,vert)+sum(K(s[i][a],right[i][a]) for i in range(4) for a in range(3)); mix=lambda M,i:[sum(M[a][c]*s[i][c] for c in range(3)) for a in range(3)]
        S.ops=[(S.inside,S.MA,S.MB)]; Vb,Db,Vt,Dt=mix(Mv,0),mix(Md.T,0),mix(Mv.T,3),mix(Md,3)
        for p in range(3): S.ops+=[(K(Vb[p],I),S.r[0][p],S.MB),(K(I,Vb[p])+K(Db[p],I),S.r[1][p],S.MB),(K(I,Db[p]),S.r[2][p],S.MB),(K(I,Vt[p]),S.MA,S.s[2][p]),(K(Vt[p],I)+K(I,Dt[p]),S.MA,S.s[1][p]),(K(Dt[p],I),S.MA,S.s[0][p])]
        S.OA=torch.stack([o for o,a,b in S.ops]); S.left=torch.stack([K(I,s[i][a]) for i in range(4) for a in range(3)]); S.right=torch.stack([K(right[i][a],I) for i in range(4) for a in range(3)])
        w=[torch.kron(a,b) for a in PS for b in PS]; S.W4=torch.stack([torch.kron(a,b) for a in w for b in w]); S.n=n
    def super(S,f): return (torch.einsum('wab,vab->wv',f.T@S.W4@f,S.W4)/16).reshape([4]*8)
    def pair(S,FL,FR,a,b):
        x=torch.einsum('PQxyzw,xbzcde->PQywbcde',FL,a); x=torch.einsum('PQywbcde,ywtuvs->PQbctvdeus',x,b); return torch.einsum('RSdues,PQbctvdeus->bPQtcRSv',FR,x).reshape(-1)
    def words(S,ops,G):
        c=(G.T@ops@G); m=len(c); c=c.reshape([m]+[2]*16)
        for k in range(8): c=torch.tensordot(c,P4/2,([1,9-k],[1,2]))
        return c.reshape(m,-1)
    def energy(S,f,G):
        F=S.super(f); FL,FR=F[0,0],F[:,:,0,0]; n=S.n; e=S.bulk; c=S.words(S.OA,G)
        for j,(o,a,b) in enumerate(S.ops): e=e+c[j]@S.pair(FL,FR,a,b)
        (UA,VA),(UB,VB)=S.cut; m=len(S.left)
        def half(c,F_,U,spec,order,V):       # operators c on the two columns of one block of G, with f of the far column traced and the density of strip A, then of strip B, attached
            a=torch.einsum(spec,F_,U).reshape(256,-1); x=(c.reshape([m]+[4]*8).permute(order).reshape(m*256,256)@a).reshape(m,16,16,16,4*n).permute(0,1,4,2,3).reshape(m*64*n,256)@V.reshape(256,4*n)
            return x.reshape(m,16,4,n,4,n).permute(1,2,4,0,3,5).reshape(256,m*n*n)          # (words after f, words before) of the column next to the cut ; (operator, kA, kB)
        X=half(S.words(S.left,G),FL,UA,'PQxyzw,xbzcdk->bPQcywdk',(0,6,7,4,8,1,2,3,5),UB.permute(2,4,0,1,3,5)); Y=half(S.words(S.right,G),FR,VA,'PQxyzw,kbdcxz->bPQcywdk',(0,2,3,4,8,1,6,7,5),VB.permute(2,4,3,5,1,0)); M=X@Y.T
        return (e+(M*F.permute(0,1,4,5,2,3,6,7).reshape(256,256)).sum())/2/S.W
    def rho(S,f):
        F=S.super(f); r=S.pair(F[0,0],F[:,:,0,0],S.MA,S.MB).reshape([4]*8)
        for k in range(8): r=torch.tensordot(r,P4/2,([0],[0]))
        r=r.permute([0,2,4,6,8,10,12,14,1,3,5,7,9,11,13,15]).reshape(256,256); return (r+r.T)/2
def fit(J,f0,G0,iters,eps=1e-3,every=5,restart=40,hist=40,save=None):
    t0=time.time(); c=[0]; best=[9,f0,G0]; f,G=f0.clone(),G0.clone(); i16=torch.triu_indices(16,16,1); i256=torch.triu_indices(256,256,1)
    while c[0]<iters:
        with torch.no_grad(): p,U=torch.linalg.eigh(G@J.rho(f)@G.T); p=p.clamp_min(0)
        sc=1/(p[i256[0]]+p[i256[1]]+eps).sqrt(); t=torch.zeros(len(i256[0]),dtype=D64,requires_grad=True); q=torch.zeros(120,dtype=D64,requires_grad=True); UG=U.T@G; one=torch.full((120,),3.,dtype=D64); m=min(restart,iters-c[0]); first=c[0]
        opt=torch.optim.LBFGS([t,q],max_iter=m,max_eval=m,history_size=hist,line_search_fn='strong_wolfe',tolerance_grad=1e-9,tolerance_change=1e-11)
        def fun():
            opt.zero_grad(); g=U@(exmap(t,sc,i256,256)@UG); h=exmap(q,one,i16,16)@f; e=J.energy(h,g); e.backward(); c[0]+=1; v=float(e.detach())
            if v<best[0]: best[:]=[v,h.detach().clone(),g.detach().clone()]
            if c[0]%every==1: print(c[0],'%.7f'%v,'gradient %.5f'%float((t.grad.norm()**2+q.grad.norm()**2)**.5),'t=%.0f'%(time.time()-t0),flush=True); save and np.savez(save,f=best[1].numpy(),G=best[2].numpy())
            return e
        opt.step(fun); f,G=pol(best[1]),pol(best[2])
        if c[0]-first<5: break
    return best[0],f,G
def load(p):
    if p.endswith('.npz'): q=np.load(p); return torch.tensor(q['f']),torch.tensor(q['G'])
    q=pickle.load(open(p,'rb')); return q if len(q)==2 else q[1:3]
if __name__=='__main__':
    J=Exact(sys.argv[1],int(sys.argv[5]) if len(sys.argv)>5 else 24); f,G=load(sys.argv[2]); t=time.time()
    with torch.no_grad(): print('start %.9f'%float(J.energy(pol(f),pol(G))),'%.1f s'%(time.time()-t),flush=True)
    if int(sys.argv[4]): e,f,G=fit(J,pol(f),pol(G),int(sys.argv[4]),save=sys.argv[3]); np.savez(sys.argv[3],f=f.numpy(),G=G.numpy()); pickle.dump((f.numpy(),G.numpy()),open(sys.argv[3].replace('.npz','')+'.pkl','wb')); print('best %.9f'%e)
