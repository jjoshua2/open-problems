from u1seam import *
import argparse; a=argparse.ArgumentParser(); a.add_argument('W',type=int);a.add_argument('m',type=int);a.add_argument('n',type=int);a.add_argument('out');a.add_argument('--init');a.add_argument('--git',type=int,default=8);a.add_argument('--keep',type=int,default=60);a.add_argument('--time',type=float,default=1e9);a.add_argument('--sweeps',type=int,default=4);a.add_argument('--newkeys',action='store_true');a=a.parse_args()
W=a.W; t0=time.time(); H=dict((( y,tuple(map(tuple,o))),c) for y,o,c in neel_strings(W)); th=None; keys=None
def widen(H,V):
    """move the couplings of a strip of V rows to one of W rows: distances and rows of the upper edge change"""
    if V==W: return H
    N=dict((( y,tuple(map(tuple,o))),c) for y,o,c in neel_strings(W)); up=lambda x,y: x*W+(y if y<V//2 else y+W-V)
    for (y0,ops),c in H.items():
        p=y0; q=[]; lo=set()
        for d,o in ops: p+=d; q.append((up(*divmod(p,V)),o)); lo.add(p%V<V//2)
        if len(lo)>1: continue
        q=sorted(q); base=q[0][0]//W*W; pr=[q[0][0]]+[z[0] for z in q[:-1]]
        k=(q[0][0]-base,tuple((z[0]-u,z[1]) for z,u in zip(q,pr))); N[k]=c
    return N
if a.init: H,th,V=pickle.load(open(a.init,'rb')); H=widen(H,V)
nn={k for k in dict((( y,tuple(map(tuple,o))),c) for y,o,c in neel_strings(W))}
def aslist(x): return [torch.tensor(x[-480:].reshape(4,120)[i],dtype=torch.float32) for i in range(4)]
S=None; X=[];R=[]; best=0; ks=None
for it in range(a.n):
    if S is None: S=optimise(W,tolist(H),[(k,6) for k in (32,64,128,256,512,1024) if k<a.m]+[(a.m,6)],log=lambda *q:0)
    else: S=optimise(W,tolist(H),[(a.m,a.sweeps)],log=lambda *q:0,S=S)
    ts=time.time()-t0; st=St(S); O=rdms(st); e0=total(st,gates(th),O) if th is not None else 0; tr=time.time()-t0
    G,t2=optimise_gates(O,MS,th,iters=a.git if th is not None else 40); e=total(st,G,O); tg=time.time()-t0; flag=''
    if e<best-1e-7: best=e; pickle.dump((H,[z.detach() for z in t2],W),open(a.out,'wb'))
    F=feedback(O,G,W,keep=a.keep,keys=keys); keys=feedback.keys if not a.newkeys else None; allk=sorted(set(F),key=repr)
    if ks is None: ks=allk
    cur=np.r_[[H.get(k,0.) for k in ks],np.concatenate([(z.numpy() if th is None else z0.double().numpy()) for z,z0 in zip(t2,th or t2)])]
    new=np.r_[[F.get(k,0.) for k in ks],np.concatenate([z.numpy() for z in t2])]; res=new-cur
    print(it,f'{e0:.6f} {e:.6f} res {np.linalg.norm(res[:-480]):.4f} {np.linalg.norm(res[-480:]):.4f} t={time.time()-t0:.0f} (state {ts:.0f} dens {tr-ts:.0f} gates {tg-tr:.0f})',flush=True)
    if time.time()-t0>a.time: break
    if it==0 and not a.init: X,R=[],[]; x=new
    else:
        X=(X+[cur])[-6:]; R=(R+[res])[-6:]
        if len(X)>2:
            dR=np.diff(np.array(R),axis=0).T; dX=np.diff(np.array(X),axis=0).T; w=np.r_[np.ones(len(ks)),.3*np.ones(480)]
            c=np.linalg.lstsq(np.vstack([dR*w[:,None],3e-2*np.linalg.norm(dR*w[:,None])*np.eye(dR.shape[1])]),np.r_[res*w,np.zeros(dR.shape[1])],rcond=None)[0]; x=cur+res-(dX+dR)@c
        else: x=new
    H=dict(zip(ks,map(float,x[:-480]))); th=aslist(x)
