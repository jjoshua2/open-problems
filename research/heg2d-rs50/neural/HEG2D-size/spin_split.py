# SPDX-License-Identifier: Apache-2.0
"""Split spectral contrasts into starting-energy tilt and residual transported cost."""
import numpy as np
from base import box,save,Path,weights
from replay import read
import wave_score as ws, mode_bank as mb, wave_forecast as wf, liquid, density_path as dp
names=['test08','test10p','test12','29s','37s','42x','test45p','test50b','test29','test37','29','37','37pol','42','blind','29x','37x']
mb.cases['test08']=(wf.folder,'29_P_29_0_08')
def info(name):
    if name=='test12':return read('changes12')
    if name.startswith('test') and name not in ['test29','test37']:return read('wave_results/'+name)['costs']
    return read('cost_changes')[name]

def inputs(name):
    folder,k=mb.cases[name]
    x=np.load(Path(folder,k+'.npz'))['rows']
    z=np.load(Path(folder,k+'_arms.npz'))['z'][1:5]
    if mb.basepoint(name)[2]:
        z=np.load(Path('cost_change',name+'.npz'))['z']
    return k,x,z

def split(name):
    k,x,z=inputs(name)
    def compute(y):
        a=z[:,y]
        w=np.array([weights(t[:,:,0]) for t in a])
        energy=dp.mat@np.sum(w*a[:,:,:,1],axis=(1,2))
        tilt=dp.mat@np.sum(w*x[y,:,0],axis=(1,2))
        return np.stack([energy,tilt,energy-tilt])
    d=compute(slice(None))
    jk=np.stack([compute(np.arange(24)!=i) for i in range(24)])
    chk=info(name)['normal']
    np.testing.assert_allclose(d[0],[chk[j]['value'][0] for j in dp.labels],rtol=0,atol=1e-7)
    err=jk.std(0,ddof=1)*23/np.sqrt(24)
    print(name,k,chk['ok'],*np.round(d,1),flush=True)
    return dict(k=k,ok=chk['ok'],values=d,jackknife=err)
if __name__=='__main__':save('spin_split.json',{name:split(name) for name in names})
