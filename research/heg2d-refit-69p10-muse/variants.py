import numpy as np, subprocess, os, sys
from common import *
# usage: variants.py evalbin Xbin params.txt
ev=read_eval(sys.argv[1]); X,la_samp,acc=read_X(sys.argv[2])
chains,per=X.shape[0],X.shape[1]
E=ev[:,0];O=ev[:,3:];la=ev[:,1]
th=np.loadtxt(sys.argv[3]);theta,cap=th[:35],th[35]
sd=O.std(0);Os=(O-O.mean(0))/sd;S=np.cov(Os.T)
F=np.array([np.cov(Os[:,k],E)[0,1] for k in range(35)])
sub=np.arange(0,len(E),4)
write_X('candX.bin',X.reshape(-1,138)[sub][None])
env=dict(os.environ,OMP_NUM_THREADS='3')
def evaluate(theta_new,cap_new,label):
    write_params('candparams.txt',theta_new,cap_new)
    subprocess.run(['./kernel','eval','candparams.txt','candX.bin','candEval.bin'],check=True,env=env)
    evn=read_eval('candEval.bin');dla=evn[:,1]-la[sub]
    w=np.exp(2*(dla-dla.max()));w/=w.mean()
    Erv=np.sum(w*evn[:,0])/np.sum(w);ess=(w.sum()**2)/(len(w)*np.sum(w**2))
    ch=sub//per;num=np.bincount(ch,weights=w*evn[:,0],minlength=chains);den=np.bincount(ch,weights=w,minlength=chains)
    jk=np.array([(num.sum()-num[c])/(den.sum()-den[c]) for c in range(chains)])
    se=np.sqrt((chains-1)/chains*np.sum((jk-jk.mean())**2))
    print(f'{label}: rwE {Erv/69*1e6:.2f} +- {se/69*1e6:.2f} gain {(E.mean()-Erv)/69*1e6:.2f} ESSfrac {ess:.3f} dla_sd {dla.std():.3f} eloc_sd {evn[:,0].std()/69*1e6:.1f}',flush=True)
    return Erv
print('bank E',E.mean()/69*1e6,'chainSE',E.reshape(chains,per).mean(1).std(ddof=1)/np.sqrt(chains)/69*1e6)
if len(sys.argv)>4 and sys.argv[4]=='caps':
    for cap_new in [0.25,0.75,1.0,1.5,1e30]:
        evaluate(theta,cap_new,f'cap {cap_new} same theta')
def direction(lam,mask=None):
    if mask is None: mask=np.ones(35,bool)
    d=np.zeros(35); d[mask]=np.linalg.solve(S[np.ix_(mask,mask)]+lam*np.eye(mask.sum()),-F[mask]); return d
for lam,radii,mask,label in [
    (0.03,[0.03,0.05,0.08,0.12],None,'lam0.03 all'),
    (0.3,[0.05],None,'lam0.3 all'),
]:
    d=direction(lam,mask);norm=np.sqrt(d@S@d)
    for radius in radii:
        evaluate(theta+d*(radius/norm)/sd,cap,f'{label} r{radius}')
