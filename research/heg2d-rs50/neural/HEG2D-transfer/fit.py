# SPDX-License-Identifier: Apache-2.0
"""Fit two systems by linear response. No moments from the test system enter."""
from common import *
def unpack(z):
    p=int(np.sqrt(z.shape[1]-1))-1
    assert z.shape[1]==2+2*p+p*p
    return z[:,0],z[:,1],z[:,2:2+p],z[:,2+p:2+2*p],z[:,2+2*p:].reshape(-1,p,p)
def weights(y):
    w=np.exp(y-y.max())
    return w/w.sum()
def moments(z):
    log,e,F,M,K=unpack(z)
    w=weights(log)
    k=(w@K.reshape(len(e),-1)).reshape(K.shape[1:])
    f=(w*(e-w@e))@F+.5*(w@M)
    return k,f
def fits(mats,train):
    def fit(name,n,reg=.001):
        K,b=[np.mean(a,axis=0) for a in zip(*[(mats[s,name,'K'][:n,:n]*dims(s)[1]/50,
              mats[s,name,'b'][:n]*dims(s)[1]/50) for s in train])]
        return -np.linalg.solve(K+reg*np.diag(K.diagonal()),b)
    models={}
    for name in ('box1','local1','box0','local0'):
        models[name+'_old']=(name,seedpar)
        models[name+'_two']=(name,fit(name,7))
    for label,n in [('pair',6),('radial',7),('angular',28)]:
        models[label]=('phi',fit('phi',n))
    return models
def series(z,a):
    log,e,F,M,K=unpack(z)
    a=np.pad(a,(0,F.shape[1]-len(a)))
    val=e+M@a+K.reshape(len(e),-1)@np.outer(a,a).ravel()
    return np.column_stack([log+2*F@a,val]).reshape(32,-1,2)
def metrics(s):
    z=dict(np.load(root/f'map{s}.npz'))
    z['phi']=np.load(root/f'phi{s}.npz')['local']
    F,B=unpack(z['phi'])[2::2]
    np.testing.assert_allclose(F[::2,:7],unpack(z['local0'])[2],atol=1.e-10)
    np.testing.assert_allclose(B[::2,:7,:7],unpack(z['local0'])[4],atol=1.e-9)
    return z
def getfit():
    mats={}
    for g in groups:
        for s in g[:2]:
            for k,z in metrics(s).items():
                mats[s,k,'K'],mats[s,k,'b']=moments(z)
    return mats
def emit(mats):
    both=groups[0][:2]+groups[1][:2]
    models={'shared':fits(mats,both)}
    for g in groups:models[g[2]]=fits(mats,g[:2])
    return models
if __name__=='__main__':
    mats=getfit()
    np.savez_compressed(root/'moments.npz',**{'/'.join(k):v for k,v in mats.items()})
    models=emit(mats)
    (root/'models.json').write_text(json.dumps({s:{k:[name,a.tolist()] for k,(name,a) in d.items()} for s,d in models.items()},indent=2))
    for g in groups:
        for s in g:
            z=metrics(s)
            d={'base':z['phi'][:,:2].reshape(32,-1,2)}
            for name,pre in [(g[2],''),('shared','all_')]:
                for k,(feature,a) in models[name].items():
                    if pre and k.endswith('_old'):continue
                    d[pre+k]=series(z[feature],a)
            rawdata=np.load(root/f'{s}.npz')
            np.savez_compressed(root/f'series_{s}.npz',**d,rates=rawdata['rates'],seed=rawdata['seed'],sha=rawdata['sha'])
