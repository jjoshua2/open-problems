from gates import *; import sys,pickle,time
W,m,iters=int(sys.argv[1]),int(sys.argv[2]),int(sys.argv[3]); init,out=sys.argv[4:6]; dt=torch.float32
Ms=dict(h=rot(1),v=rot(-1),d=rot(-1)); mod,th=pickle.load(open(init,'rb')); t0=time.time()
S=optimise(mod,[(m,14)],log=lambda *a,**k:0); st=State(S.AL,S.C[-1]); iu=torch.triu_indices(16,16,1)
A0=[a.reshape(2*m,m).double() for a in st.A]; q=st.R; P=[None]*W
for y in reversed(range(W)):
    e,u=torch.linalg.eigh(q); P[y]=(u*(e.clamp_min(0)+1e-6)**-.5)@u.T; a=st.A[y]; q=a[0]@q@a[0].T+a[1]@q@a[1].T
X=[torch.zeros(2*m,m,dtype=dt,requires_grad=True) for _ in range(W)]; th=[t.float().clone().requires_grad_(True) for t in th]; Rcur=[st.R]
def build():
    A=[]
    for a,p,x in zip(A0,P,X):
        M=a+x.double()@p; L=torch.linalg.cholesky(M.T@M); A.append(torch.linalg.solve_triangular(L,M.T,upper=False).T.reshape(2,m,m))
    return A
def energy():
    A=build(); s=State.__new__(State); s.W=W;s.m=m;s.A=A
    with torch.no_grad():
        R=Rcur[0]
        for _ in range(60):
            for a in reversed(A): R=a[0]@R@a[0].T+a[1]@R@a[1].T
        R=(R+R.T)/2/R.trace(); Rcur[0]=R
    for _ in range(20):
        for a in reversed(A): R=a[0]@R@a[0].T+a[1]@R@a[1].T
    s.R=R; O=rdms(s,Ms); G=[]
    for t in th: K=torch.zeros(16,16,dtype=dt).index_put((iu[0],iu[1]),t); G.append(torch.linalg.matrix_exp(K-K.T))
    b=0
    s._val=lambda ins: (lambda L: (L*s.R.T).sum())(chain(s,ins))
    s.val=s._val
    for y in range(2,W-2):
        b=b+bnd(s,(0,y),(1,y),Ms['h'])
        if y+1<W-2: b=b+bnd(s,(0,y),(0,y+1),Ms['v'])+bnd(s,(0,y+1),(1,y),Ms['d'])
    return (2*b+seam_energy(O,G,Ms))/2/W,s,O,G
def chain(s,ins):
    I={x*W+y:o for (x,y),o in ins.items()}; L=None
    for p in range(min(I),(max(I)//W+1)*W):
        a=s.A[p%W]; b=torch.einsum('st,tab->sab',I[p],a) if p in I else a
        L=a[0].T@b[0]+a[1].T@b[1] if L is None else a[0].T@(L@b[0])+a[1].T@(L@b[1])
    return L
def bnd(s,p,q,M): return sum(float(M[a][b])*s.val({p:SO[a],q:SO[b]}) for a in range(3) for b in range(3) if M[a][b]!=0)
opt=torch.optim.LBFGS(X+th,lr=1,max_iter=iters,history_size=40,line_search_fn='strong_wolfe',tolerance_grad=1e-9,tolerance_change=1e-10); n=[0]
def f():
    opt.zero_grad(); e=energy()[0]; e.backward(); n[0]+=1
    if n[0]%10==1: print(n[0],f'{e.item():.7f} t={time.time()-t0:.0f}',flush=True)
    return e
opt.step(f)
with torch.no_grad(): e,s,O,G=energy()
print('final',e.item()); O={k:v.detach() for k,v in O.items()}
pickle.dump((feedback(O,G,Ms,W),[t.detach() for t in th]),open(out,'wb')); pickle.dump(([a.numpy() for a in s.A],s.R.numpy()),open(out+'.state','wb'))
