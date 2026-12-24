import numpy as np, subprocess, os, json
from common import *
env=dict(os.environ,OMP_NUM_THREADS='2')
def evalX(Xs,params='params-final.txt',tag='gate'):
    write_X(f'{tag}X.bin',np.asarray(Xs)[None,:,:])
    subprocess.run(['./kernel','eval',params,f'{tag}X.bin',f'{tag}Eval.bin'],check=True,env=env)
    return read_eval(f'{tag}Eval.bin')
X,la,acc=read_X('confirmFinalX.bin'); base=X[:,0,:].copy()  # 128 configs
ev0=evalX(base)
res={}
# periodicity: shift electron0 by L in x, electron1 by -L in y
Xp=base.copy();Xp[:,0]+=L;Xp[:,3]-=L
evp=evalX(Xp);res['periodicity_max_dlogabs']=float(np.max(np.abs(evp[:,1]-ev0[:,1])))
res['periodicity_sign_same']=bool(np.all(evp[:,2]==ev0[:,2]))
# translation all by (0.37L,-0.11L)
Xt=base.copy();Xt[:,0::2]+=0.37*L;Xt[:,1::2]-=0.11*L
evt=evalX(Xt);res['translation_max_dlogabs']=float(np.max(np.abs(evt[:,1]-ev0[:,1])))
# antisymmetry swap electrons 0 and 1
Xs=base.copy();Xs[:,[0,1,2,3]]=Xs[:,[2,3,0,1]]
evs=evalX(Xs);res['swap_max_dlogabs']=float(np.max(np.abs(evs[:,1]-ev0[:,1])))
res['swap_sign_flips']=bool(np.all(evs[:,2]==-ev0[:,2]))
# squeeze compression factors
for c in [0.5,0.7,0.85]:
    Xc=L/2+c*(base-L/2)
    evc=evalX(Xc)
    res[f'squeeze{c}']=dict(logabs_mean=float(evc[:,1].mean()),logabs_max=float(evc[:,1].max()),
                            eloc_uHa_e_mean=float(evc[:,0].mean()/21*1e6),finite=bool(np.all(np.isfinite(evc))))
res['ordinary_logabs_mean']=float(ev0[:,1].mean());res['ordinary_logabs_max']=float(ev0[:,1].max())
# cusp: u'(0) numeric from theta
th=np.loadtxt('params-final.txt');Lc=L/2
cu=np.concatenate([[th[0]],[(3*Lc**2*th[0]-1/3)/Lc**3],th[1:8]])
def u(s):
    return (s-Lc)**3*np.polyval(cu[::-1],s) if s<Lc else 0.0
for h in [1e-2,1e-3,1e-4]:
    res[f'cusp_fd_h{h}']=float((u(h)-u(0))/h)
print(json.dumps(res,indent=1));json.dump(res,open('gates.json','w'),indent=1)
