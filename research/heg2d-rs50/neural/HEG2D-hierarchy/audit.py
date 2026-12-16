# SPDX-License-Identifier: Apache-2.0
"""Deterministic compression checks on earlier checkpoints. No large-cell sampling."""
from cluster import *
from cases import SELECTED,key_for
E=Path(os.environ['E'])
old=['21_P_21_0_75','37_P_37_0_40','37_P_37_0_75','42_P_21_21_50','58_P_29_29_50','74_P_37_37_50']
def data(label):
    if label in SELECTED:
        params=np.load(E/'models'/label/'params.npz')
        x=np.load(E/'metrics'/(label+'.npz'))['x'][:4]
    else:
        params=np.load(T/'states'/('square_'+label)/'params.npz')
        x=np.load('probes/'+label+'.npz')['x']
    return params,x.reshape(len(x),-1,2)
def run(label):
    params,x=data(label)
    n=x.shape[1]
    s=key_for(label)
    t=np.array([1.,.85,.7,.55,.4,.3,.25,.22,.19,.16,.14,.12,.10,.08,.06,.04])
    y=(.5+(x[None]-.5)*t[:,None,None,None]).reshape(-1,n,2)
    v,w=sjb(y,s,params,True)
    w=w.reshape(-1,len(x),n)
    v=v.reshape(-1,len(x))
    diff=lambda a:a-a[0]
    out=dict(scales=t.tolist(),max_seed_w=float(w[0].max()))
    for tag,z in [('original',v),('capped',v-w.sum(2)+cap(w).sum(2)),('zero',v-w.sum(2))]:
        out[tag]=diff(z).tolist()
    return out
if __name__=='__main__':
    out={k:run(k) for k in old+list(SELECTED)}
    for k,r in out.items():print(k,round(r['max_seed_w'],2),*[round(float(np.max(r[tag][1:])),1) for tag in ['original','capped','zero']])
    save('audit.json',out)
