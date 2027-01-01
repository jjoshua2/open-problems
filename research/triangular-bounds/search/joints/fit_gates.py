"""python fit_gates.py STRIP.pkl CHI OUT.pkl ITERS [START.pkl or -] [EPS] [SEED]: fits f and G on the strip state of strip_state.py, with CHI edge numbers (use at least 20: with fewer the
fit exploits the projection of the edges and the energy is false; the last line checks it with 48).

Plain gradient steps on G stall.  A step is written G <- U exp(K) U^T G, where U, p diagonalise the density matrix at the output of G, with K_ij scaled by 1/sqrt(p_i+p_j+EPS)."""
from layout import *
def rho_words(J,f):
    I16=torch.eye(16,dtype=D64); K=torch.stack([torch.kron(a,b) for a in PS for b in PS]); W4=torch.stack([torch.kron(a,b) for a in K for b in K]); F=(torch.einsum('wab,vab->wv',f.T@W4@f,W4)/16).reshape(16,16,16,16)
    L=J.L1x(None,None,F); R=J.R2x(None,None,F); r=torch.einsum('ijx,ijy->xy',L,R).reshape([4]*8)       # <word>; density = sum <W> W / 256
    for k in range(8): r=torch.tensordot(r,P4/2,([0],[0]))       # appends (row, column) of spin k
    r=r.permute([0,2,4,6,8,10,12,14,1,3,5,7,9,11,13,15]).reshape(256,256); return (r+r.T)/2
def exmap(t,sc,iu,n): K=torch.zeros(n,n,dtype=D64).index_put((iu[0],iu[1]),t*sc); return torch.linalg.matrix_exp(K-K.T)
def pol(G):
    for _ in range(6): G=1.5*G-.5*G@(G.T@G)
    return G
def fit(J,f0,G0,iters,eps=1e-3,log=print,every=10,restart=60,hist=40,save=None,tol=0):
    t0=time.time(); c=[0]; best=[9,None,None]; f,G=f0.clone(),G0.clone(); i16=torch.triu_indices(16,16,1); i256=torch.triu_indices(256,256,1); last=9
    while c[0]<iters:
        with torch.no_grad(): p,U=torch.linalg.eigh(G@rho_words(J,f)@G.T); p=p.clamp_min(0)
        sc=1/(p[i256[0]]+p[i256[1]]+eps).sqrt(); t=torch.zeros(len(i256[0]),dtype=D64,requires_grad=True); q=torch.zeros(120,dtype=D64,requires_grad=True); UG=U.T@G; one=torch.full((120,),3.,dtype=D64)
        m=min(restart,iters-c[0]); opt=torch.optim.LBFGS([t,q],max_iter=m,max_eval=m,history_size=hist,line_search_fn='strong_wolfe',tolerance_grad=1e-9,tolerance_change=1e-11); first=c[0]
        def fun():
            opt.zero_grad(); g=U@(exmap(t,sc,i256,256)@UG); h=exmap(q,one,i16,16)@f; e=J.energy(h,g); e.backward(); c[0]+=1; v=float(e.detach())
            if v<best[0]: best[:]=[v,h.detach().clone(),g.detach().clone()]
            if every and c[0]%every==1: log(c[0],'%.6f'%v,'gradient %.5f'%float((t.grad.norm()**2+q.grad.norm()**2)**.5),'t=%.0f'%(time.time()-t0),flush=True)
            return e
        opt.step(fun); f,G=pol(best[1]),pol(best[2]); save and pickle.dump((f,G),open(save,'wb'))
        if c[0]-first<5 or last-best[0]<tol: break
        last=best[0]
    return best[0],f,G
if __name__=='__main__':
    c,et,eb=pickle.load(open(sys.argv[1],'rb')); n=int(sys.argv[2]); J=FG(c,c,et.cut(n),eb.cut(n)); g=torch.Generator().manual_seed(int(sys.argv[7]) if len(sys.argv)>7 else 0)
    if len(sys.argv)>5 and sys.argv[5]!='-': f,G=pickle.load(open(sys.argv[5],'rb'))
    else: K=.03*torch.randn(16,16,dtype=D64,generator=g); f=torch.linalg.matrix_exp(K-K.T); K=.01*torch.randn(256,256,dtype=D64,generator=g); G=torch.linalg.matrix_exp(K-K.T)
    e,f,G=fit(J,f,G,int(sys.argv[4]),float(sys.argv[6]) if len(sys.argv)>6 else 1e-3,save=sys.argv[3]); pickle.dump((f,G),open(sys.argv[3],'wb')); print('best',e); J=FG(c,c,et.cut(48),eb.cut(48)); print('48 edge numbers',[round(float(x),7) for x in J.energy(f,G,True)])
