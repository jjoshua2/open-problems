"""stored numbers of the operators X: python whole.py STATE.pkl STEP OUT.pkl ROUNDS : rounds X, then finds L at fixed X and evaluates the floor.
OUT: (whole numbers, T, beta, step, A0, err); OUT.L: [L]"""
import program as K, sys, numpy as np, pickle, math; f32=np.float32
def state(name,T=None):
    """sum of X_j(R) - X_j(h R) over the terms on a region, divided by T, as operators on the regions of the program"""
    d=pickle.load(open(name,'rb')); T=T or round(math.exp(d['lt'][0])*2**20)/2**20; new=[None]*len(K.OVERLAPS)
    for (i,j,r,m),X in zip(d['overlaps'],d['X']):
        r=[tuple(q) for q in r]; k=next(k for k,(R,_) in enumerate(K.OVERLAPS) if set(R)==set(r)); R=K.OVERLAPS[k][0]; rp=K.paths(len(R)); w=K.word([r.index(p) for p in R]); mi={tuple(v):q for q,v in m.items()}; g=K.word([R.index(tuple(mi[p])) for p in R]) if set(mi)==set(R) else None; s=K.moved(R,K.mirror) if set(map(K.mirror,R))==set(R) else None; out=new[k] or {S:0. for S in rp.dim}
        for S,x in X.items(): y=rp.both(w,S,np.asarray(x,float)); y=y if g is None else y-rp.both(g,S,y); y=y if s is None else (y+rp.both(s,S,y))/2; out[S]=out[S]+(y+y.T)/2/T
        new[k]=out
    return new,T,d
def whole(new,step,beta=2.0):
    I=[]; Q=[]
    for j,((R,maps),c,odd,Y) in enumerate(zip(K.OVERLAPS,K.CLASSES,K.ODD,new)):
        if Y is None: I.append(np.zeros(0,int)); Q.append({S:np.zeros((n,n)) for S,n in K.paths(len(R)).dim.items()}); continue
        cl=K.classes(R,c,beta,5+j); ref,o=K.plan(cl,odd); v=np.concatenate([(t*(cl[S,k][0].T@Y[S]@cl[S,m][0]))[i] for S,k,m,t,i in ref])[o]
        print('region',j,'average that should vanish %.1e'%(max(float(abs(K.averaged(K.paths(len(R)),R,maps,S,Y[S])[0]).max()) for S in Y) if set(map(maps[0],R))==set(R) else -1),'back %.1e'%max(float(abs(K.unpack(R,cl,odd,v)[S]-Y[S]).max()) for S in Y),'norm %.3f'%np.linalg.norm(v))
        q=np.rint(v/step).astype(int); q=q[:len(q)-int((q[::-1]!=0).argmax())]; I.append(q); print('region',j,len(v),'stored',len(q),flush=True); Q.append(K.unpack(R,cl,odd,step*q))
    return I,Q
if __name__=='__main__':
    step,beta=float(sys.argv[2]),2.0; new,T,d=state(sys.argv[1]); I,Q=whole(new,step); A0,err=K.exponent([{S:T*x for S,x in q.items()} for q in Q],T); K.say('exponent')
    import lattices,search as SM,run as R0; cc=SM.Cluster(lattices.get('kagome'),R0.NAMES['kagome16'][1],R0.NAMES['kagome16'][2],f32); Bt=[tuple(p) for p in cc.A]; assert tuple(cc.c[0])==K.SITES[-1]
    wl=K.word([Bt.index(p) for p in K.SITES[:-1]])+K.TURN[:-1]; L={q:np.asarray(K.paths(15).both(wl,q,np.asarray(x,float)),f32) for q,x in d['L'][0].items()}
    n=int(sys.argv[4]); L=K.improve(A0,T,L,[(1.,0.)]*2+[(2.9,.5)]*(n-8)+[(1.8,.2)]*4+[(1.,0.)]*2,f32); pickle.dump((I,T,beta,step,A0,err),open(sys.argv[3],'wb'),protocol=5); pickle.dump([L],open(sys.argv[3]+'.L','wb'),protocol=5)
    ev={q:np.linalg.eigh((x+x.T).astype(float)/2) for q,x in L.items()}; print('CERTIFIED',K.certify(A0,err,T,{q:w for q,(w,_) in ev.items()},{q:V for q,(_,V) in ev.items()}))
