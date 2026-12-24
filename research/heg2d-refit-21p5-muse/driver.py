"""Own driver for 21P/5 refit (Muse, Muse Spark 1.3)."""
import numpy as np, subprocess, os, json, sys
ENV=dict(os.environ, OMP_NUM_THREADS='4')
def read_X(p):
    with open(p,'rb') as f:
        h=np.fromfile(f,dtype=np.int64,count=3)
        X=np.fromfile(f,dtype=np.float64,count=h[0]*h[1]*42).reshape(h[0],h[1],42)
        la=np.fromfile(f,dtype=np.float64,count=h[0]*h[1])
        acc=np.fromfile(f,dtype=np.float64,count=h[0])
    return X,la,acc
def write_X(p,X):
    X=np.asarray(X,float)
    if X.ndim==2: X=X[None]
    with open(p,'wb') as f:
        np.array([X.shape[0],X.shape[1],42],dtype=np.int64).tofile(f); X.tofile(f)
def read_eval(p):
    with open(p,'rb') as f:
        h=np.fromfile(f,dtype=np.int64,count=2)
        return np.fromfile(f,dtype=np.float64,count=h[0]*h[1]).reshape(h)
def write_params(p,th,cap=0.5):
    open(p,'w').write(' '.join(repr(float(v)) for v in th)+f' {cap!r}\n')
def load_params(p):
    v=np.loadtxt(p); return v[:35],float(v[35])
def sample(params,seed,chains,warm,per,thin,step,init,out,initfile=None):
    cmd=['./kernel5','sample',params,str(seed),str(chains),str(warm),str(per),
         str(thin),str(step),init,out]
    if initfile: cmd.append(initfile)
    subprocess.run(cmd,check=True,env=ENV,stderr=subprocess.DEVNULL)
def evaluate(params,xbin,out):
    subprocess.run(['./kernel5','eval',params,xbin,out],check=True,env=ENV)
    return read_eval(out)
def stats(ev,chains,per):
    e=ev[:,0]/21*1e6
    cm=e.reshape(chains,per).mean(1)
    return dict(n=len(e),E=float(e.mean()),sd=float(e.std(ddof=1)),
                chainSE=float(cm.std(ddof=1)/np.sqrt(chains)),
                logabs=float(ev[:,1].mean()))
def sr_candidates(ev,theta,cap,label,masks,lams,radii,xbin,chains,per,stride=16):
    """SR directions per mask/lam, scaled to trust radius in S metric,
    scored by exact reweighting on the bank (screening only)."""
    E=ev[:,0]; O=ev[:,3:]; la=ev[:,1]
    X,_,_=read_X(xbin); Xf=X.reshape(-1,42)
    sd=O.std(0); Os=(O-O.mean(0))/sd
    S=np.cov(Os.T)
    F=np.array([np.cov(Os[:,k],E)[0,1] for k in range(35)])
    print(label,'bank E',E.mean()/21*1e6,'sd',E.std()/21*1e6)
    print('F uHa/e per std:',np.round(F/21*1e6,2))
    sub=np.arange(0,len(E),stride)
    write_X('candX.bin',Xf[sub])
    results=[]
    for maskname,mask in masks.items():
        for lam in lams:
            d=np.zeros(35)
            d[mask]=np.linalg.solve(S[np.ix_(mask,mask)]+lam*np.eye(int(mask.sum())),-F[mask])
            norm=np.sqrt(d@S@d)
            for radius in radii:
                th_new=theta+d*(radius/norm)/sd
                write_params('candparams.txt',th_new,cap)
                evn=evaluate('candparams.txt','candX.bin','candEval.bin')
                dla=evn[:,1]-la[sub]
                w=np.exp(2*(dla-dla.max())); w/=w.mean()
                Erv=np.sum(w*evn[:,0])/np.sum(w)
                ess=(w.sum()**2)/(len(w)*np.sum(w**2))
                ch=sub//per
                num=np.bincount(ch,weights=w*evn[:,0],minlength=chains)
                den=np.bincount(ch,weights=w,minlength=chains)
                jk=np.array([(num.sum()-num[c])/(den.sum()-den[c]) for c in range(chains)])
                se=np.sqrt((chains-1)/chains*np.sum((jk-jk.mean())**2))
                gain=(E[sub].mean()-Erv)/21*1e6
                print(f'{maskname} lam{lam} r{radius}: rewE {Erv/21*1e6:.2f}+-{se/21*1e6:.2f} '
                      f'gain {gain:.2f} ESSfrac {ess:.3f} dla_sd {dla.std():.3f}',flush=True)
                results.append(dict(mask=maskname,lam=lam,radius=radius,
                    E=float(Erv/21*1e6),se=float(se/21*1e6),gain=float(gain),
                    ess=float(ess),theta=th_new.tolist()))
    return results
def save_npz(path,theta,cap):
    np.savez(path,u_par=theta[:8],eta_par=theta[8:16],p=theta[16:20],
             c3=theta[20:35],u_anti=np.zeros(8),eta_anti=np.zeros(8),
             tcap=np.array(cap))
