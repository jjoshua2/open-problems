# SPDX-License-Identifier: Apache-2.0
"""Recompute primary contrasts without resampling or reconstructing the physical maps."""
from data import *
from imbalance import k as spin
from bridge import measure
from candidate import long
import sys


def pack(k,folder):
    base,R,z=fresh(k,folder)
    kin=np.load(folder+'/'+k+'_kin.npz')['kin']
    local=[(l,base[:,:,1]+z[:,:,2+j,2]+kin[:,:,j],f,0*m,K)
           for j,(l,e,f,m,K) in enumerate(R[2:])]
    ys=corners(R[2:])+corners(local)
    if k==targets[0]:
        ys.extend([evaluate(r,reciprocal(40)) for r in [R[-1],local[-1]]])
    np.savez_compressed(folder+'/'+k+'_arms.npz',y=np.stack(ys))


def check(k,folder):
    if '--pack' in sys.argv:pack(k,folder)
    ys=np.load(folder+'/'+k+'_arms.npz')['y']
    raw=np.load(folder+'/'+k+'.npz')
    assert np.all(raw['rates'][:,0]>0)
    if k==targets[0]:
        b=raw['rows'][:,:,0]
        prior=stats(np.stack([0*b,b],-1))
        expected=read('plain40')[dict(draws='previous',repeat='repeat')[folder]]
        for j,name in enumerate(['original','laplacian']):
            np.testing.assert_allclose(gain(stats(ys[8+j]),prior),expected[name]['vs_start'])
    for j in [0,1]:
        d=details(ys[4*j:4*j+4])
        if folder=='repeat':
            if k==targets[0]:
                if j:continue
                ref=read('plain40')['sampling']
            else:
                ref=read('confirm')[['original','mapped'][j]]
        elif j:
            ref=read('local')[k]
        else:
            ref=read('new')[k] if k!=spin else read('spin')['sampling']
        for a in keys+['rhat','ess','peak_chain','loo_range','jack_cov']:
            np.testing.assert_allclose(d[a],ref[a],atol=1e-7,rtol=1e-7)
        assert min(d['ess'])>=.15 and max(d['peak_chain'])<=.25
    if folder=='draws':
        d=read('cubic')[k]
        for a in keys:
            np.testing.assert_allclose(d['forecast'][a][0]-d['actual'][a][0],d['residual'][a][0])
    print(folder,k,'OK')


def read(name):
    return json.loads(Path(name+'.json').read_text())


def bridge():
    r=np.load('archive/third.npz')
    a,b,c=[measure(r['z'][:,:,j],v) for j,v in [(0,spectral),(1,long),(1,spectral)]]
    np.testing.assert_allclose((a[:,:,0]+b[:,:,0])/2,r['logs'],atol=1e-8,rtol=0)
    for y in [a,b,c]:y[:,:,0]-=r['logs']
    for name,sl in [('all',np.s_[:,:]),('even',np.s_[::2]),('odd',np.s_[1::2]),
                    ('first',np.s_[:,:60]),('last',np.s_[:,60:])]:
        s,t,u=[stats(y[sl]) for y in [a,b,c]]
        for j,value in zip(['primary','coefficients','length'],[gain(t,s),gain(t,u),gain(u,s)]):
            np.testing.assert_allclose(value,read('third')[name][j])
    assert np.all(r['refresh'][0,1::2]) and r['rates'].min()>.5
    print('Capped 26/50 OK')


if __name__=='__main__':
    for k in targets+[spin]:check(k,'draws')
    for k in [targets[0],targets[2]]:check(k,'repeat')
    for s in [*read('stress').values(),read('spin')['stress'],read('confirm')['stress'],read('plain40')['stress']]:
        assert max(s['maxima'].values())<0
    bridge()
