import sys; sys.path.insert(0,'/home/user/kag'); import argparse; a=argparse.ArgumentParser()
for k,d in dict(init='N_pure2_100.pkl',state='',out='o.pkl',circuit='b').items(): a.add_argument('--'+k,default=d)
for k,d in dict(m=110,n=30,keep=60,git=12,cycles=0,sweeps=2,half=0,seed=1,H=4,H0=4,time=600).items(): a.add_argument('--'+k,type=int,default=d)
A=a.parse_args(); sys.argv=['x','4','96','1','o']
from su2k import *
lat=Kagome(A.H); n=lat.n; net=Net(lat,circuit(A.circuit,A.H)); net.compile(); F,th=pickle.load(open(A.init,'rb'))[-2:]; F=widen(F,A.H0,A.H); t0=time.time()
if len(th)!=len(net.gid): t1=net.start(.01); t1[-len(th):]=th; th=t1
if A.state: S=pickle.load(open(A.state,'rb'))[0]; S.setH(su2.Mpo(n,terms(F)))
else: S=su2.Strip(n,su2.Mpo(n,terms(strip_model(lat))),seed_dims(n,A.half),seed=A.seed); grow(S,20,8,2); S.setH(su2.Mpo(n,terms(F)))
grow(S,A.m,0); [S.sweep() for _ in range(4)]; X=[];R=[];ks=None;keys=None;best=0
for it in range(A.n):
    if it: S.setH(su2.Mpo(n,terms(F))); (grow(S,A.m,A.cycles,A.sweeps) if A.cycles else [S.sweep() for _ in range(A.sweeps)])
    ts=time.time()-t0; st=St(S.u1()); O=net.densities(st); e0=net.total(st,O,net.gates(th)); t2=net.optimise(O,th,A.git); e=net.total(st,O,net.gates(t2))
    N=feedback(net,O,net.gates(t2),keep=A.keep,keys=keys); keys=feedback.keys
    if ks is None: ks=sorted(set(N),key=repr)
    nt=sum(len(t) for t in th); cur=np.r_[[F.get(k,0.) for k in ks],np.concatenate([t.numpy() for t in th])]; new=np.r_[[N.get(k,0.) for k in ks],np.concatenate([t.numpy() for t in t2])]; res=new-cur
    if e<best: best=e; pickle.dump((S,F,t2),open(A.out,'wb'))
    print(it,S.size(),f'{e0:.6f} {e:.6f} res {np.linalg.norm(res[:-nt]):.4f} {np.linalg.norm(res[-nt:]):.4f} t={time.time()-t0:.0f} (state {ts:.0f}) ops {sum(sum(c.values()) for c in S.H.count)//n}',flush=True)
    if time.time()-t0>A.time: break
    x=new
    if it:
        X=(X+[cur])[-6:];R=(R+[res])[-6:]
        if len(X)>2: dR=np.diff(np.array(R),axis=0).T; dX=np.diff(np.array(X),axis=0).T; c=np.linalg.lstsq(np.vstack([dR,3e-2*np.linalg.norm(dR)*np.eye(dR.shape[1])]),np.r_[res,np.zeros(dR.shape[1])],rcond=None)[0]; x=cur+res-(dX+dR)@c
    F=dict(zip(ks,map(float,x[:-nt]))); i=0; th=[]
    for t in t2: th.append(torch.tensor(x[len(ks)+i:len(ks)+i+len(t)])); i+=len(t)
