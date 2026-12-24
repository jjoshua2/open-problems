import numpy as np, subprocess, os, sys
from common import *
ev=read_eval(sys.argv[1]); X,la_s,acc=read_X(sys.argv[2]); chains,per=X.shape[:2]
E=ev[:,0];O=ev[:,3:];la=ev[:,1]
th=np.loadtxt(sys.argv[3]);theta,cap=th[:35],th[35]
sd=O.std(0);Os=(O-O.mean(0))/sd;S=np.cov(Os.T)
F=np.array([np.cov(Os[:,k],E)[0,1] for k in range(35)])
print('F uHa/e/std',np.round(F/21*1e6,1),flush=True)
sub=np.arange(0,len(E),4); write_X('candX.bin',X.reshape(-1,42)[sub][None])
env=dict(os.environ,OMP_NUM_THREADS='2')
def evaluate(tn,capn,label,save=None):
    write_params('candparams.txt',tn,capn)
    subprocess.run(['./kernel','eval','candparams.txt','candX.bin','candEval.bin'],check=True,env=env)
    evn=read_eval('candEval.bin');dla=evn[:,1]-la[sub]
    w=np.exp(2*(dla-dla.max()));w/=w.mean(); Erv=np.sum(w*evn[:,0])/np.sum(w)
    ess=(w.sum()**2)/(len(w)*np.sum(w**2))
    ch=sub//per;num=np.bincount(ch,weights=w*evn[:,0],minlength=chains);den=np.bincount(ch,weights=w,minlength=chains)
    jk=np.array([(num.sum()-num[c])/(den.sum()-den[c]) for c in range(chains)])
    se=np.sqrt((chains-1)/chains*np.sum((jk-jk.mean())**2))
    print(f'{label}: rwE {Erv/21*1e6:.2f} +- {se/21*1e6:.2f} gain {(E.mean()-Erv)/21*1e6:.2f} ESS {ess:.3f} dla_sd {dla.std():.3f} sd {evn[:,0].std()/21*1e6:.0f}',flush=True)
    if save: write_params(save,tn,capn)
    return Erv
print('bankE',E.mean()/21*1e6)
for capn in [0.25,0.75,1.0,1e30]: evaluate(theta,capn,f'cap{capn}')
for lam in [0.3,1.0]:
    d=np.linalg.solve(S+lam*np.eye(35),-F); norm=np.sqrt(d@S@d)
    for radius in [0.02,0.04,0.06,0.09]:
        evaluate(theta+d*(radius/norm)/sd,cap,f'lam{lam} all r{radius}',save=f'cand-lam{lam}-r{radius}.txt')
