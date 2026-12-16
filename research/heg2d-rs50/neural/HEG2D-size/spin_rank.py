# SPDX-License-Identifier: Apache-2.0
"""Test the frozen scalar projection and measure how much response survives between independent halves."""
import spin_dense as ex
import spin14_input as rd
import spin_modes as sm, spin_response as sr
from spin_split import dp,read,save,Path,weights,np,box
from base import fields,positions
from size_eval import delta_fn
initial=['equal','middle','high','control','polar','outer']
def gradient(y,z):
    a=z.reshape(-1,5,8)
    values=[]
    for j,b in enumerate(y):
        u=b.reshape(-1,2)
        w=weights(u[:,0])
        e=u[:,1]
        values.append(w@a[:,j+1]+(w*(e-w@e))@a[:,0])
    return (dp.mat@np.array(values))[:3]

def metrics(y,m):
    s=np.linalg.svd(y,compute_uv=False)
    n=np.linalg.norm(y)
    return np.array([s[0]**2/n**2,np.linalg.norm(y-m)/n,np.linalg.norm(y[2])/n,
                     np.linalg.norm(y[0]+y[1])/n])

def review(name):
    folder,k=sm.inputs(name)
    y=np.load(Path(folder,k+'_arms.npz'))['z'][1:5]
    v=np.load(Path('spin26',name+'_jets.npz'))['z']
    a=gradient(y,v)
    t=sr.theory(k)
    m=np.array([t['exact'][0],-t['exact'][0],np.zeros(8)])
    if name in ex.cases:np.testing.assert_allclose(m,read('shell_forecast')[name],rtol=1e-10,atol=1e-10)
    obs=sm.calculate(name)
    np.testing.assert_allclose(a,obs['derivative'][-1,:3],rtol=1e-10,atol=1e-9)
    met=metrics(a,m)
    jk=[]
    # One uniform and one compressed chain in each consecutive pair.
    for i in range(24):
        ok=np.arange(24)!=i
        jk.append(metrics(gradient(y[:,ok],v[ok]),m))
    err=np.std(jk,axis=0,ddof=1)*23/np.sqrt(24)
    def half(b):
        ix=(np.arange(24)//2)%2==b
        return gradient(y[:,ix],v[ix])
    A,B=half(0),half(1)
    def score(f,g):
        u=np.linalg.svd(f,full_matrices=False)[0][:,0]
        return np.linalg.norm(u@g)**2/np.linalg.norm(g)**2
    cross=[score(A,B),score(B,A)]
    analytic=np.linalg.norm(t['exact']-a)/np.linalg.norm(a)
    print(name,np.round(met,4),np.round(err[:2],4),np.round(cross,4),round(analytic,3),flush=True)
    return dict(values=met,jackknife=err,cross=cross,full_model_error=analytic,measurement=obs,
                rank_pass=bool(met[0]>.98),price_pass=bool(met[1]<.2))
def study(names):
    rd.register()
    return {j:review(j) for j in names}
if __name__=='__main__':
    import sys
    if len(sys.argv)>1:study(sys.argv[1:])
    else:save('spin26/rank.json',study(initial+list(ex.cases)))
