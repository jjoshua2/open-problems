# SPDX-License-Identifier: Apache-2.0
"""Four energy prices from positive-definite geometric continuation on short training data."""
from arc_score import *
import arc_bridge as br
import arc_density as density
from arc_affine import extrapolate
from scipy.linalg import eigh
ratio=42/50

def anchors():
    out={}
    for j in [16,20]:
        t=move(bank('tilt',j),vec(j))
        assert describe(t[0])['ok']
        out[str(j)]=response(*t)[1][:10,:10]
    return out

def law(H,j,arms,r,mode='geometric'):
    a,b=[np.asarray(H[str(i)]) for i in (16,20)]
    lam,V=eigh(b,a)
    assert lam.min()>0
    t=(j-16)/4
    g=(a@V*lam**t)@V.T@a
    if mode=='fixed':g=a
    if mode=='linear':g=a+t*(b-a)
    scale=np.r_[np.full(4,np.sqrt(50/r)),np.full(6,50/r)]
    x,y=[scale*(np.array(arms[k]['b'][:10])-arms['old']['b'][:10]) for k in ('spectral','pair')]
    full=(x+y)@g@(x+y)
    return dict(interaction=-2*x@g@y,fit=full,spectral=full-y@g@y,pair=full-x@g@x)
def plan():
    H=json.loads((root/'gram.json').read_text())
    base=locked('balance')
    pred={}
    estimates={}
    for j in range(16,33,2):
        old=vec(j)
        b=extrapolate(j)
        s=old.copy()
        s[:4]=b[:4]
        p=old.copy()
        p[4:]=b[4:]
        arms={}
        for key,v in dict(old=old,fit=b,spectral=s,pair=p).items():
            v[4:]*=np.sqrt(ratio)
            arms[key]=dict(b=v)
        pred[str(j)]=arms
        estimates[str(j)]={mode:law(H,j,arms,42,mode) for mode in ('geometric','fixed','linear')}
    return dict(proposal=np.array(base['proposal'])*np.sqrt(ratio),cap_shift=base['cap_shift'],pred=pred,prices=estimates)
if __name__=='__main__':
    if sys.argv[1]=='lock':
        save(root/'gram.json',anchors())
        np.savez(root/'metric_model.npz',**density.native(ratio))
        save(root/'metric_lock.json',plan())
        for j,d in plan()['prices'].items():print(j,np.round(list(d['geometric'].values()),3))
    elif sys.argv[1]=='sample':br.sample('metric',1782000,lambda:density.coefficients(ratio),ratio)
    else:
        z=br.bridge('metric','26_P_13_13_42')
        np.savez_compressed(root/'metric_arms.npz',**z)
        save(root/'metric_results.json',report('metric',z))
