import numpy as np,time,pbf,sym,loc,hubbf as H
st,d=pbf.load('final.npz'); R=sym.Resp(st,(.4,),1); A=loc.Resp(st,(.4,),1); c,c0=d['coef'],float(d['c0']); L=st.geo.L; x=d['x'][:16].copy(); r=H.seeds(16,1); t=time.time(); oc,oe,ol,ow,info=R.srun(c,c0,x,r,burn=2,ns=1,thin=1); print('time',time.time()-t,info,'E/L',oe.mean()/L)
# independent: log and sign of every shift from scratch, with the parity of the reordering, and the local energy by differences of from-scratch amplitudes for one configuration
def amp(X):
    out=0; ls=[]
    for m in R.map:
        Y=np.zeros_like(X); Y[:,m]=X; p=np.ones(len(X))
        for q in range(len(X)):
            for b in (1,2): z=m[np.flatnonzero(X[q]&b)]; p[q]*=(-1)**int(np.triu(z[:,None]>z[None],1).sum()%2)
        f,_,_,l=A.feat(Y,h=False); ls.append((l,(c0+f.astype(float)@c)*st.evaluate(Y,eloc=False)[2]*p))
    ref=np.max([l for l,_ in ls],0); return np.array([np.exp(l-ref)*a for l,a in ls]),ref
X=oc[0]; a,ref=amp(X); S=a.sum(0); print('log',abs(np.log(abs(S))+ref-ol[0]).max(),'weights',abs(a/S-ow[0].T).max())
nn=st.geo.nn.reshape(L,4); worst=0
for q in range(2):
    x0=X[q]; Y=[];sg=[]
    for t in (1,2):
        o=(x0&t)>0
        for i in np.flatnonzero(o):
            for j in nn[i]:
                if not o[j]: y=x0.copy(); y[i]^=t; y[j]^=t; Y.append(y); lo,hi=min(i,j),max(i,j); sg.append((-1)**int(o[lo+1:hi].sum()))
    b,rf=amp(np.array(Y)); E=8*(x0==3).sum()-(np.array(sg)*b.sum(0)*np.exp(rf-ref[q])).sum()/S[q]; worst=max(worst,abs(E-oe[0,q])); print('E',E,oe[0,q])
