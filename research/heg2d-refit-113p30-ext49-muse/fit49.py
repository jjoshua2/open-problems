import numpy as np, subprocess, os, sys, json
from common import *
# usage: fit.py evalbin Xbin theta_in.txt theta_out.txt label
evalbin,xbin,thin_path,thout_path,label=sys.argv[1:6]
ev=read_eval(evalbin)
X,la_samp,acc=read_X(xbin); chains,per=X.shape[0],X.shape[1]
E=ev[:,0]; O=ev[:,3:]; la=ev[:,1]
th=np.loadtxt(thin_path); theta,cap=th[:49],th[49]
print(f'{label}: nsamp {len(E)} E uHa/e {E.mean()/113*1e6:.3f} sd {E.std()/113*1e6:.2f} '
      f'chainSE {E.reshape(chains,per).mean(1).std(ddof=1)/np.sqrt(chains)/113*1e6:.3f} acc {acc.mean():.3f}')
sd=O.std(0); Os=(O-O.mean(0))/sd
S=np.cov(Os.T); F=np.array([np.cov(Os[:,k],E)[0,1] for k in range(49)])
evl=np.linalg.eigvalsh(S)
print('S eigenvalues min/max',evl[:5],evl[-3:])
print('F (uHa/e per std param)',np.round(F/113*1e6,2))
# held-out chain split gradient check for ridge choices
idx=np.arange(len(E)).reshape(chains,per)
half=idx[:chains//2].ravel(); half2=idx[chains//2:].ravel()
for lam in [0.003,0.01,0.03,0.1,0.3]:
    d=np.linalg.solve(S+lam*np.eye(49),-F)
    # predicted first-order gain at trust radius 0.5 using other half F
    F2=np.array([np.cov(Os[half2,k],E[half2])[0,1] for k in range(49)])
    scale=0.5/np.sqrt(d@S@d)
    print(f'lam {lam}: |d|_S {np.sqrt(d@S@d):.3f} pred gain@r0.5 full {-2*scale*(F@d)/113*1e6:.2f} '
          f'heldoutF {-2*scale*(F2@d)/113*1e6:.2f} uHa/e')
lam=0.03
d=np.linalg.solve(S+lam*np.eye(49),-F)
norm=np.sqrt(d@S@d)
# candidate trust radii, evaluate reweighted on subset (every other sample)
sub=np.arange(0,len(E),16)
write_X('candX.bin',X.reshape(-1,226)[sub][None,:,:])
env=dict(os.environ,OMP_NUM_THREADS='2')
results=[]
for radius in [0.05,0.1,0.15,0.2,0.3]:
    dphi=d*(radius/norm)
    theta_new=theta+dphi/sd
    write_params('candparams.txt',theta_new,cap)
    subprocess.run(['./kernel49','eval','candparams.txt','candX.bin','candEval.bin'],check=True,env=env)
    evn=read_eval('candEval.bin')
    dla=evn[:,1]-la[sub]
    w=np.exp(2*(dla-dla.max())); w/=w.mean()
    Erv=np.sum(w*evn[:,0])/np.sum(w)
    essfrac=(w.sum()**2)/(len(w)*np.sum(w**2))
    # chain jackknife-ish: chain means of weighted sums (subset chains: per/2 each)
    ch=sub//per
    num=np.bincount(ch,weights=w*evn[:,0],minlength=chains)
    den=np.bincount(ch,weights=w,minlength=chains)
    # delete-one-chain jackknife
    jk=np.array([(num.sum()-num[c])/(den.sum()-den[c]) for c in range(chains)])
    se=np.sqrt((chains-1)/chains*np.sum((jk-jk.mean())**2))
    print(f'radius {radius}: reweighted E {Erv/113*1e6:.3f} +- {se/113*1e6:.3f} uHa/e '
          f'gain vs bank mean {(E.mean()-Erv)/113*1e6:.3f} ESSfrac {essfrac:.3f} dla sd {dla.std():.3f}')
    results.append((radius,Erv,se,essfrac,theta_new))
best=min(results,key=lambda t:t[1])
print('best radius',best[0])
write_params(thout_path,best[4],cap)
np.savez(thout_path+'.npz',theta=best[4],cap=cap,radius=best[0],
         **{'u_par':best[4][0:8],'eta_par':best[4][8:16],'p':best[4][16:24],'c3':best[4][24:49],
            'u_anti':np.zeros(8),'eta_anti':np.zeros(8),'tcap':np.array(cap)})
with open(label+'-fit.json','w') as f:
    json.dump({'bank_E_uHa_e':E.mean()/113*1e6,'candidates':[(r,float(e/113*1e6),float(s/113*1e6),float(es)) for r,e,s,es,_ in results]},f,indent=1)
