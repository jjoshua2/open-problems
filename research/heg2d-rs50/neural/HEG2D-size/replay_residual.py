# SPDX-License-Identifier: Apache-2.0
"""Replay from the archived banks, including failed diagnostics."""
import residual_audit as audit, residual_final as final, residual_flat as flat
import residual_score as ab, residual_readout as nn, residual_noise as noise
import residual_more as more, residual_polar as polar, residual_edge as edge
from residual_lock import *
def same(a,b):
    if a is None:
        assert b is None
    elif isinstance(a,dict):
        assert a.keys()==b.keys()
        for k,v in a.items():same(v,b[k])
    elif isinstance(a,(list,tuple)):
        for x,y in zip(a,b,strict=True):same(x,y)
    elif isinstance(a,str):assert a==b
    else:np.testing.assert_allclose(a,b,atol=1.e-7,rtol=1.e-8)
def check():
    load=audit.readfile
    def get(k):return load(folder/(k+'.json'))
    same(lock(),get('endpoints'))
    same(size(),read('fourth'))
    same(more.more(),read('fifth'))
    for k,d in lock().items():
        raw=np.load('cell/'+k+'.npz')
        a=np.load('cell/'+k+'_eval.npz')
        assert int(raw['seed'])==d['seed'] and int(raw['r'])==d['r'] and raw['tri']
        np.testing.assert_allclose(a['log'].reshape(24,80),raw['data'][:,:,53],atol=1.e-7,rtol=0)
        np.testing.assert_array_equal(a['rows'][:,:,2:54],raw['data'][:,:,:52])
        assert max(load('cell/'+k+'_checks.json')['errors'].values())<1.e-6
        same(ab.cs.report(k),load('cell/'+k+'_results.json'))
    for s in ab.cases:
        tag=s.replace(':','_')
        assert max(get(tag+'_checks').values())<1.e-6
        same(ab.score(s),get(tag+'_results'))
    for s in nn.sets:same(nn.summarize(s),get(s.split(':')[0]+'_readout'))
    for k,d in {**size(),**more.more()}.items():
        n,tri,r,z=polar.fetch(k)
        assert [n,tri,r,int(z['seed'])]==[d[j] for j in ['n','tri','r','seed']]
        assert max(read(k+'_checks')['errors'].values())<1.e-6
        same(polar.score_gauss(k),read(k+'_gauss'))
    for k in polar.polar+list(more.more()):
        same(polar.score(k),get(k+'_polar'))
        same(edge.evaluate(k),get(k+'_edge'))
        if k in more.more():same(more.vsbase(k),get(k+'_vsbase'))
    same({k:flat.test(k) for k in polar.polar},get('flat'))
    for key,f in [('price',audit.pricing),('slope',audit.science),('noise',noise.noise),('all',final.results)]:same(f(),get(key))
    print('Verified endpoints, matched ablations, readout fits, polarized holdouts and statistical audit.')
if __name__=='__main__':check()
