# SPDX-License-Identifier: Apache-2.0
"""Evaluate the density-transported neural states and the mixture itself."""
from first_bridge import *
import cell_score as cs
from scipy.special import logsumexp
cases=['early','late','transfer']
pairs=[('prior','add'),('plasma','plus'),('prior','plasma'),('prior','warm'),('ref','warm'),('ref','prior'),('ref','plus'),('ref','add'),('ref','plasma'),('add','plus')]
@njit(cache=True,parallel=True)
def potentials(x):
    y=np.empty(len(x))
    for i in prange(len(x)):y[i]=b.potential(x[i])/(26*L)
    return y
def source(name):
    z=np.load(folder/(name+'.npz'))
    x=z['x'].reshape(-1,53)
    return int(z['r']),x[:,:52].reshape(-1,26,2).copy(),x[:,52],z['rates'],z['offset']
def score(name):
    r,x,guide,rates,offset=source(name)
    p=potentials(x)
    s=r/50.
    Z,G,P={},{},{}
    for i in ['final',8,0]:
        for tag in tags:
            if i!='final' and tag=='ref':continue
            key=tag if i=='final' else str(i)+'_'+tag
            a=at(tag,r,i)
            P[key]=pressure(a,x[::80])
            e,_,g=batch(x,a)
            E=1e6*((e-p)/s**2+p/s)
            W=2*logs(x,a)-guide
            Z[key]=np.stack([W,E],1).reshape(24,80,2)
            if i=='final':G[key]=g
    V=np.stack([Z[key].reshape(-1,2) for key in tags])
    t=V[:,:,0]-2*offset[:,None]
    diff=abs(logsumexp(t,axis=0)).max()
    assert diff<1e-7,diff
    w=np.exp(t)
    g=np.stack(list(G.values()))
    variance=(w*np.sum(g*g,2)).sum(0)-np.sum(np.einsum('ij,ijk->jk',w,g)**2,1)
    proposal=(w*V[:,:,1]).sum(0)-1e6/(52*(s*L)**2)*variance
    np.savez_compressed(folder/(name+'_native.npz'),**Z,proposal=proposal.reshape(24,80),diff=diff,pressure=np.array(list(P.values())))
    np.savez('.first/'+name+'.npz',**G)
def describe(name,mode='native'):
    r,x,guide,rates,offset=source(name)
    z=dict(np.load(folder/(name+'_native.npz')))
    diff=z.pop('diff').item()
    p=z.pop('proposal')
    prop=cs.describe(np.stack([p*0,p],axis=-1))
    rho=cs.rhat((abs(np.exp(2j*np.pi*x).mean(1))**2).mean(1).reshape(24,80))
    if mode!='native':z=dict(np.load(folder/(name+'_'+mode+'.npz')))
    press=z.pop('pressure')
    P=dict(zip(z,press,strict=True))
    ok=bool(prop['ok'] and rates[:,0].min()>0 and rho<=1.05 and diff<1e-7 and max(np.load(folder/(name+'_native.npz'))['pressure'][:len(tags)])<0)
    arms={k:cs.describe(a) for k,a in z.items()}
    gains={}
    def compare(a,b):
        if a=='ref' and b=='0_warm':
            np.testing.assert_array_equal(z[a],z[b])
            return
        v=cs.diag([z[a],z[b]],{0:1,1:-1})
        v['admit']=bool(ok and cs.valid(v) and all(P[k]<0 and arms[k]['ok'] for k in (a,b)))
        gains[a+'-'+b]=v
    for prefix in ['','8_','0_']:
        def key(a):return a if a=='ref' else prefix+a
        for a,b in pairs:
            if key(a) in z and key(b) in z:compare(key(a),key(b))
    for tag in tags:
        for prefix in ['8_','0_']:
            if prefix+tag in z:compare(prefix+tag,tag)
    if 'shape' in z:
        for a in ['ref','shape','dual','resid','wide','scalar']:
            if a!='ref':compare('ref',a)
        for a,b in [('shape','dual'),('shape','scalar'),('scalar','dual'),('wide','wide_dual')]:compare(a,b)
    return dict(ok=ok,proposal=prop,mode=rho,move=rates[:,0].min(),error=diff,pressure=P,arms=arms,gains=gains)
def report(name,mode='native'):
    a=describe(name,mode)
    save(name+'_'+mode,a)
    print(name,mode,a['ok'],a['mode'],a['proposal']['ok'],flush=True)
    for k,v in a['gains'].items():
        if k.startswith('0_'):continue
        print(k,np.round(v['value'],4),v['admit'],flush=True)
if __name__=='__main__':
    for name in sys.argv[1:]:
        score(name)
        report(name)
