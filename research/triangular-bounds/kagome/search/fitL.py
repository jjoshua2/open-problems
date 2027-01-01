"""few-body start for the average of L: python fitL.py Q.pkl L.pkl OUT.pkl iterations"""
from fast import *; import pickle, math, time
SITES=K.SITES; REG=[[SITES[i] for i in r] for r in (sorted((0,1,2,3,4,5,6,7,12,13,14,15)),sorted((0,1,2,3,4,5,8,9,10,11,12,13)))]
f32=np.float32; C=K.paths(16); WORDS=[K.front(R)[::-1]+K.TURN for R in REG]; UNDO=[[(j,-1) for j in K.PAIRS]+K.front(R) for R in REG]
def up(x,out=None):
    out=out or {S:[np.zeros((len(k),)*2,f32) for k in K.SECTORS[S]] for S in C.dim}
    for R,w,y in zip(REG,WORDS,x):
        for S in out:
            M=C.both(w,S,C.sum(len(R),y,S,f32))
            for z,k in zip(out[S],K.SECTORS[S]): z+=M[np.ix_(k,k)]
    return out
def down(B):
    res=[{q:np.zeros((n,n),f32) for q,n in K.paths(len(R)).dim.items()} for R in REG]
    for S,b in B.items():
        M=np.zeros((C.dim[S],)*2,f32)
        for x,k in zip(b,K.SECTORS[S]): M[np.ix_(k,k)]=x
        for R,w,r in zip(REG,UNDO,res):
            Y=C.both(w,S,M)
            for q,l in C.cut(len(R))[S]: r[q]+=f32((S+1)/(q+1))*Y[l,l]
    return res
if __name__=='__main__':
    I,T,beta,step,A0,err=pickle.load(open(sys.argv[1],'rb')); L=pickle.load(open(sys.argv[2],'rb'))[0]; t0=time.time(); tg={S:[np.zeros((len(k),)*2) for k in K.SECTORS[S]] for S in C.dim}; K.lift({q:x.astype(float) for q,x in L.items()},tg)
    E={S:[np.linalg.eigh(a+t) for a,t in zip(A0[S],tg[S])] for S in tg}; top=max(float(w[-1]) for b in E.values() for w,_ in b); z=top+math.log(sum((S+1)*np.exp(w-top).sum() for S,b in E.items() for w,_ in b)); print('value',-T*z,time.time()-t0,flush=True)
    DEL=float(sys.argv[5]) if len(sys.argv)>5 else 0.; W={S:[((v*np.maximum(np.exp((w-top)/4),DEL)*math.exp((top-z)/4))@v.T).astype(f32) for w,v in b] for S,b in E.items()}; W2={S:[x@x for x in b] for S,b in W.items()}; del E
    c0=sum((S+1)*float((x@x*t).sum()) for S in tg for x,t in zip(W2[S],tg[S])); tg={S:[(t-c0*np.eye(len(t))).astype(f32) for t in b] for S,b in tg.items()}
    norm=lambda D:sum((S+1)*float(((x@d@x)**2).sum()) for S in D for x,d in zip(W[S],D[S]))**.5; n0=norm(tg); print('norm',n0,time.time()-t0,flush=True)
    dot=lambda x,y:sum(float((p[S]*q[S]).sum())*(S+1) for p,q in zip(x,y) for S in p); app=lambda B:{S:[x@b@x for x,b in zip(W2[S],B[S])] for S in B}
    rho=down({S:[x@x for x in b] for S,b in W2.items()}); pre=[]
    for r in rho:
        mx=max(float(np.linalg.eigvalsh(y)[-1]) for y in r.values()); o={}
        for S,y in r.items(): x,v=np.linalg.eigh((y+y.T)/2); o[S]=(v/np.maximum(x,1e-7*mx)**.5)@v.T
        pre.append(o)
    M=lambda G:[{S:p[S]@g[S]@p[S] for S in g} for p,g in zip(pre,G)]
    g=down(app(tg)); x=[{S:np.zeros_like(y) for S,y in r.items()} for r in g]; z_=M(g); p=z_; gz=dot(g,z_)
    for k in range(int(sys.argv[4])):
        Ap=down(app(up(p))); al=gz/dot(p,Ap); x=[{S:u_[S]+f32(al)*v_[S] for S in u_} for u_,v_ in zip(x,p)]; g=[{S:u_[S]-f32(al)*v_[S] for S in u_} for u_,v_ in zip(g,Ap)]; z_=M(g); n=dot(g,z_); p=[{S:u_[S]+f32(n/gz)*v_[S] for S in u_} for u_,v_ in zip(z_,p)]; gz=n
        if k%5==4: d=up(x); print(k+1,'misfit %.4f of %.3f'%(norm({S:[a-b for a,b in zip(tg[S],d[S])] for S in tg}),n0),'%.0f s'%(time.time()-t0),flush=True); pickle.dump((REG,x,c0,T),open(sys.argv[3],'wb'))
