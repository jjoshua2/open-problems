from net import *
import argparse; a=argparse.ArgumentParser(); a.add_argument('H',type=int);a.add_argument('m',type=int);a.add_argument('n',type=int);a.add_argument('out');a.add_argument('--circuit',default='b');a.add_argument('--init');a.add_argument('--git',type=int,default=20);a.add_argument('--keep',type=int,default=40);a.add_argument('--time',type=float,default=1e9);a.add_argument('--sweeps',type=int,default=5);a=a.parse_args()
def circuit(name,H):
    B=[[(x,H-1,2),(x,H-1,0),(x,H-1,1),(x,H,0),(x-1,H,1)] for x in (0,1)]
    # link gates: the horizontal bonds between neighbouring bow ties, B(x-1),A(x) above and B(x-1)... below
    L=[[(x,H-1,1),(x+1,H-1,0),(x,H,0),(x,H,1)] for x in (0,1)]     # neighbours along both chains that lie in different bow ties
    LU=[[(x,H-1,1),(x+1,H-1,0)] for x in (0,1)]; 
    # deeper bow ties centred on the edge sites' own C neighbours are inside a strip and need no gate
    HX=[[(x,H-1,2),(x,H-1,1),(x+1,H-1,0),(x,H,0),(x,H,1)] for x in (0,1)]
    d={'b':[B],'bb':[B,B],'blb':[B,L,B],'lb':[L,B],'bl':[B,L],'hb':[HX,B],'l':[L]}
    return d[name]
def main():
    lat=Kagome(a.H); n=lat.n; net=Net(lat,circuit(a.circuit,a.H)); print(net.info(),'log2 size',max(np.log2(b) for c,b in net.compile()),'cost %.1e'%sum(c for c,b in net.compile()),flush=True)
    F=strip_model(lat); th=net.start(.02); S=None; X=[];R=[];ks=None;keys=None;best=0;t0=time.time()
    if a.init:
        F,t1=pickle.load(open(a.init,'rb'))
        if len(t1)==len(th): th=t1
    for it in range(a.n):
        st_=strings(F,n)
        if S is None: S=optimise(n,st_,[(k,6) for k in (32,64,128,256,512,1024) if k<a.m]+[(a.m,8)],neel=False,start=[i%2 for i in range(n)],log=lambda *q:0)
        else:
            if it%3==0: S.truncate(int(a.m*.85)); S.expand(a.m)
            S=optimise(n,st_,[(a.m,a.sweeps)],S=S,log=lambda *q:0)
        ts=time.time()-t0; st=St(S); O=net.densities(st); e0=net.total(st,O,net.gates(th)); tr=time.time()-t0; t2=net.optimise(O,th,a.git if it else 40); G=net.gates(t2); e=net.total(st,O,G); tg=time.time()-t0
        if e<best-1e-7: best=e; pickle.dump((F,t2),open(a.out,'wb'))
        N=feedback(net,O,G,keep=a.keep,keys=keys); keys=feedback.keys
        if ks is None: ks=sorted(set(N),key=repr)
        nt=sum(len(t) for t in th); cur=np.r_[[F.get(k,0.) for k in ks],np.concatenate([t.numpy() for t in th])]; new=np.r_[[N.get(k,0.) for k in ks],np.concatenate([t.numpy() for t in t2])]; res=new-cur
        print(it,f'{e0:.6f} {e:.6f} res {np.linalg.norm(res[:-nt]):.4f} {np.linalg.norm(res[-nt:]):.4f} t={time.time()-t0:.0f} (state {ts:.0f} dens {tr-ts:.0f} gates {tg-tr:.0f})',flush=True)
        if time.time()-t0>a.time: break
        x=new
        if it or a.init:
            X=(X+[cur])[-6:];R=(R+[res])[-6:]
            if len(X)>2:
                dR=np.diff(np.array(R),axis=0).T; dX=np.diff(np.array(X),axis=0).T; c=np.linalg.lstsq(np.vstack([dR,3e-2*np.linalg.norm(dR)*np.eye(dR.shape[1])]),np.r_[res,np.zeros(dR.shape[1])],rcond=None)[0]; x=cur+res-(dX+dR)@c
        F=dict(zip(ks,map(float,x[:-nt]))); i=0; th=[]
        for t in t2: th.append(torch.tensor(x[len(ks)+i:len(ks)+i+len(t)])); i+=len(t)
if __name__=='__main__': main()
