# SPDX-License-Identifier: Apache-2.0
"""Second training seed and two new evaluation ensembles. Same SR budget."""
from first_balance import balanced
import first_train as ft
from first_bridge import *
from first_score import source,potentials,cs,logsumexp
arms=['ref','prior','plasma','plus','pure','shift','warm']
contrasts=[('plasma','shift'),('pure','shift'),('prior','shift'),('plus','shift'),('plasma','plus'),('ref','warm'),('prior','warm'),('prior','pure')]
def run():
    old=ft.setup
    try:
        for key in arms[1:]:
            ft.setup=balanced if key in ('pure','shift') else old
            ft.train(key,1797000,882,'2')
    finally:ft.setup=old
def model(key,r,j='final'):
    return at(key if key=='ref' else key+'2',r,j)
def sample(name,r,seed):
    m=pack([model(k,r) for k in arms])
    a,rates=bridge(m,seed,1)
    assert np.isfinite(a).all() and rates[:,:,0].min()>0
    np.savez_compressed(folder/(name+'.npz'),x=a[0],rates=rates[0],r=r,seed=seed,offset=m[-1])
def evaluate(name):
    r,x,guide,rates,offset=source(name)
    p=potentials(x)
    s=r/50
    Z,G,P={},{},{}
    for j in ['final',0,8]:
        for k in arms:
            if k=='ref' and j!='final':continue
            key=k if j=='final' else str(j)+'_'+k
            a=model(k,r,j)
            P[key]=pressure(a,x[::80])
            e,_,g=batch(x,a)
            E=1e6*((e-p)/s**2+p/s)
            W=2*logs(x,a)-guide
            Z[key]=np.stack([W,E],1).reshape(24,80,2)
            if j=='final':G[key]=g
    V=np.stack([Z[key].reshape(-1,2) for key in arms])
    t=V[:,:,0]-2*offset[:,None]
    diff=abs(logsumexp(t,axis=0)).max()
    assert diff<1e-7
    w=np.exp(t)
    g=np.stack(list(G.values()))
    variance=(w*np.sum(g*g,2)).sum(0)-np.sum(np.einsum('ij,ijk->jk',w,g)**2,1)
    proposal=(w*V[:,:,1]).sum(0)-1e6/(52*(s*L)**2)*variance
    np.savez_compressed(folder/(name+'_native.npz'),**Z,proposal=proposal.reshape(24,80),diff=diff,pressure=list(P.values()))
def result(name):
    r,x,guide,rates,offset=source(name)
    z=dict(np.load(folder/(name+'_native.npz')))
    diff=z.pop('diff').item()
    p=z.pop('proposal')
    prop=cs.describe(np.stack([p*0,p],axis=-1))
    rho=cs.rhat((abs(np.exp(2j*np.pi*x).mean(1))**2).mean(1).reshape(24,80))
    press=z.pop('pressure')
    P=dict(zip(z,press,strict=True))
    ok=bool(prop['ok'] and rates[:,0].min()>0 and rho<=1.05 and diff<1e-7 and max(press[:len(arms)])<0)
    diag={k:cs.describe(a) for k,a in z.items()}
    gains={}
    for t in ['','0_','8_']:
        for i,j in contrasts:
            a,b=(t+i if i!='ref' else i),t+j
            if a=='ref' and b=='0_warm':continue
            v=cs.diag([z[a],z[b]],{0:1,1:-1})
            v['admit']=bool(ok and cs.valid(v) and all(P[k]<0 and diag[k]['ok'] for k in (a,b)))
            gains[a+'-'+b]=v
    return dict(ok=ok,proposal=prop,mode=rho,move=rates[:,0].min(),error=diff,pressure=P,arms=diag,gains=gains)
if __name__=='__main__':
    if sys.argv[1]=='train':run()
    else:
        for name,r,seed in [('repeat',50,1801300),('out',42,1801400)]:
            if sys.argv[1]=='draw':sample(name,r,seed)
            evaluate(name)
            a=result(name)
            save(name+'_native',a)
            print(name,a['ok'],flush=True)
            for k,d in a['gains'].items():print(k,np.round(d['value'],4),d['admit'],flush=True)
