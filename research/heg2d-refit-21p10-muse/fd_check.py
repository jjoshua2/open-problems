import numpy as np, subprocess, os
from common import *
th,cap=theta_from_npz('params-orig.npz')
X,_,_=read_X('testX.bin'); x=X[0,1].copy()
env=dict(os.environ,OMP_NUM_THREADS='2')
def eval_rows(Xs,params='params-orig.txt'):
    write_X('fdX.bin',np.asarray(Xs)[None,:,:])
    subprocess.run(['./kernel','eval',params,'fdX.bin','fdEval.bin'],check=True,env=env)
    return read_eval('fdEval.bin')
base=eval_rows([x])[0]
print('base eloc logabs',base[0],base[1])
# grad+lap FD
for h in [0.02,0.01]:
    Xs=[]; 
    for k in range(42):
        xp=x.copy();xp[k]+=h;Xs.append(xp)
        xm=x.copy();xm[k]-=h;Xs.append(xm)
    ev=eval_rows(Xs); la=ev[:,1].reshape(42,2)
    grad=(la[:,0]-la[:,1])/(2*h); lap=np.sum(la[:,0]+la[:,1]-2*base[1])/h**2
    kin=-0.5*(lap+grad@grad)
    ew=read_eval('testEw.bin')[1,0]
    print(f'h={h} FD eloc {kin+ew:.10f} C {base[0]:.10f} diff {kin+ew-base[0]:.3e} lap {lap:.6f} |grad| {np.sqrt(grad@grad):.6f}')
# O FD with per-param steps scaled
scales=np.array([1e-8]*8+[1e-9]*8+[1e-4]*4+[1e-4]*15)
# u/eta coefficients tiny; use relative-ish steps: O*step should be ~1e-4
steps=np.where(np.abs(base[3:])>0,1e-4/np.maximum(np.abs(base[3:]),1e-12),1e-6)
steps=np.minimum(steps, np.abs(th)*0.01+1e-12)
print('steps',steps)
Ofd=[]
for k in range(35):
    for sgn in [1,-1]:
        th2=th.copy();th2[k]+=sgn*steps[k];write_params('fdparams.txt',th2,1e30)
        Ofd.append(eval_rows([x],'fdparams.txt')[0,1])
Ofd=np.array(Ofd).reshape(35,2); Ofd=(Ofd[:,0]-Ofd[:,1])/(2*steps)
print('O C  ',base[3:])
print('O FD ',Ofd)
print('O diff abs',np.abs(base[3:]-Ofd))
print('O diff rel',np.abs(base[3:]-Ofd)/(np.abs(Ofd)+1))
