# SPDX-License-Identifier: Apache-2.0
"""Preimage energy expansion for the newly sampled 26/50 capped neural trial."""
from sample26 import params,b,nb,nn,njit,prange,L,N,np,time
from energy26 import field,capped
from generate import chunk
from law import terms
from report import evaluate,stats,unpack,gain,save
import sys

@njit(cache=True,parallel=True)
def gradients(y,par):
    u,c,p,w,bb,a,bc,coeff=par
    out=np.empty((len(y),52))
    for i in prange(len(y)):
        x=y[i]
        v=nb.kinetic_with_grad(x,u,c,p,bc)[2]
        h=nn.corr_derivs(x,w,bb,a)[0]
        r=capped(field(x,c,coeff),4.)[1]
        out[i]=v+h+r
    return out

def generate(key):
    start=time.process_time()
    r=np.load(key+'.npz')
    raw=np.load('draws/repair_'+key+'.npz')
    np.testing.assert_allclose(raw['y'][:,::60],r['probes'])
    e=(r['e']+r['gain']*r['f'][:,:,0,1:].sum(-1)).ravel()
    x=raw['y'][:,:,:52].copy().reshape(-1,N,2)
    u=gradients(x,(*params()[:-1],params()[-1]*float(r["gain"])))
    print('gradients',time.process_time()-start,flush=True)
    z=np.vstack([chunk(N,50,L,1.,x[i:i+32],u[i:i+32],u[i:i+32],e[i:i+32],np.zeros(32),i==0)
                 for i in range(0,len(e),32)]).reshape(32,240,2,54)
    assert np.isfinite(z).all()
    # Retain only the two pair, motion and two rational features used here.
    ids=[0,1,6,7]
    reduced=[]
    for i in [0,1]:
        l,e0,F,M,K=unpack(z[:,:,i])
        block=K[:,:,ids,:][:,:,:,ids]
        reduced.append(np.concatenate([l[...,None],e0[...,None],F[:,:,ids],M[:,:,ids],block[:,:,*np.triu_indices(4)]],axis=-1))
    np.savez_compressed(key+'_motion.npz',z=np.stack(reduced,axis=2),ids=ids)
    print('total CPU seconds',time.process_time()-start,flush=True)

def analyze(key):
    r=np.load(key+'.npz')
    e=r['e']+r['gain']*r['f'][:,:,0,1:].sum(-1)
    d=np.load(key+'_motion.npz')
    result={}
    for index,duration in [(1,'full'),(0,'half')]:
        z=d['z'][:,:,index]
        K=np.empty((*e.shape,4,4))
        i,j=np.triu_indices(4)
        K[:,:,i,j]=K[:,:,j,i]=z[:,:,10:]
        row=z[:,:,0],z[:,:,1],z[:,:,2:6],z[:,:,6:10],K
        m={'start':stats(np.stack([np.zeros_like(e),e],axis=-1))}
        for name,c in terms('26_P_13_13_50').items():
            assert np.count_nonzero(c)==np.count_nonzero(c[d['ids']])
            m[name]=stats(evaluate(row,c[d['ids']]))
        out={}
        for name,v in m.items():
            out[name]=dict(energy=v[0],ess=v[3],max_chain=v[5],**{'vs_'+t:gain(v,ref) for t,ref in m.items()})
            print(duration,name,'vs start %+.2f±%.2f vs ref %+.2f±%.2f ESS %.3f chain %.3f'%(*out[name]['vs_start'],*out[name]['vs_reference'],v[3],v[5]))
        result[duration]=out
    return result
if __name__=='__main__':
    for key in (['zero'] if '--zero-only' in sys.argv else ['cap','zero']):
        if '--generate' in sys.argv:generate(key)
        save(key+'_motion.json',analyze(key))
