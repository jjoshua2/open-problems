import numpy as np, struct, sys, json
def read_eval(path):
    d=open(path,'rb').read(); nc,ncol=struct.unpack('<ii',d[:8])
    return np.frombuffer(d[8:]).reshape(nc,ncol)
def read_X(path):
    d=open(path,'rb').read(); nc=struct.unpack('<i',d[:4])[0]
    return np.frombuffer(d[4:]).reshape(nc,148)
def write_X(path,X):
    with open(path,'wb') as f: f.write(struct.pack('<i',len(X))); np.asarray(X,float).tofile(f)
def stats(ev,nch):
    E=ev[:,0]/74*1e6; per=len(E)//nch; cm=E.reshape(nch,per).mean(1)
    return dict(E=float(E.mean()),chainSE=float(cm.std(ddof=1)/np.sqrt(nch)),sd=float(E.std()),
                chain_means=[float(x) for x in cm],F=float(ev[:,1].mean()),ld=float(ev[:,2].mean()))
def sr_candidates(ev,ridge_list,radius_list):
    E=ev[:,0]*1e6/74; O=ev[:,3:]
    Oc=O-O.mean(0); Ec=E-E.mean()
    S=Oc.T@Oc/len(E); g=Oc.T@Ec/len(E)
    out=[]
    for ridge in ridge_list:
        A=S+ridge*np.diag(np.maximum(np.diag(S),1e-12))
        delta=-np.linalg.solve(A,g)
        for radius in radius_list:
            d=delta.copy(); n=np.linalg.norm(d)
            if n>radius: d*=radius/n
            pred=float(2*g@d + d@S@d)  # approx dE uHa/e (gradient=2g)
            out.append((ridge,radius,d,pred,float(np.linalg.norm(d))))
    return out, float(np.linalg.norm(g))
def reweighted_gain(ev_cur,ev_cand,nch):
    # samples from current; gain = E_cur - E_cand_rw (positive = candidate lower)
    dla=ev_cand[:,1]-ev_cur[:,1]
    w=np.exp(2*(dla-dla.max())); 
    Ecand=np.sum(w*ev_cand[:,0])/np.sum(w)/74*1e6
    Ecur=ev_cur[:,0].mean()/74*1e6
    ess=(w.sum()**2)/(len(w)*np.sum(w**2))
    # delete-chain jackknife of gain
    per=len(w)//nch; gains=[]
    idx=np.arange(len(w)).reshape(nch,per)
    for c in range(nch):
        m=np.ones(len(w),bool); m[idx[c]]=False
        ec=np.sum(w[m]*ev_cand[m,0])/np.sum(w[m])/74*1e6
        gains.append(ev_cur[m,0].mean()/74*1e6-ec)
    gains=np.array(gains); se=np.sqrt((nch-1)*np.sum((gains-gains.mean())**2))
    return dict(Ecur=float(Ecur),Ecand_rw=float(Ecand),gain=float(Ecur-Ecand),jackSE=float(se),ESSfrac=float(ess),dla_sd=float(dla.std()))
if __name__=='__main__':
    ev=read_eval(sys.argv[1]); nch=int(sys.argv[2])
    print('bank',json.dumps(stats(ev,nch)))
    print('O rms by block', [float(np.sqrt(np.mean(ev[:,3+i]**2))) for i in [0,8,16,24,32,40,48,58,136]])
    cands,gn=sr_candidates(ev,[0.001,0.01,0.1,1.0],[0.05,0.1,0.2,0.4])
    print('grad cov norm',gn)
    th=np.array(open('params_current.txt').read().split(),float)
    scale=np.loadtxt('scale.txt')
    for ridge,radius,d,pred,nrm in cands:
        print(f'ridge {ridge} radius {radius} pred_dE {pred:.3f} norm {nrm:.3f}')
        th2=th.copy(); th2[:138]+=d*scale
        open(f'cand_r{ridge}_rad{radius}.txt','w').write("\n".join(repr(float(x)) for x in th2)+"\n")
