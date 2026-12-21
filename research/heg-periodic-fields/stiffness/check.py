"""Regression checks using only archived JSON, the standalone spin patch and NumPy."""
from pathlib import Path
import numpy as np,json
import spin_patch as pt
root=Path(__file__).resolve().parent/'data'
def read(k):return json.loads((root/(k+'.json')).read_text())
def check():
    for p in root.glob('*.json'):json.loads(p.read_text(),parse_constant=lambda t: (_ for _ in ()).throw(ValueError(t)))
    D=read('bands');A=read('derivative');T=read('tangent');B=read('bcc')
    assert len(A)==len(T)==27 and len(D['direct'])==32
    assert max(x['error'] for x in D['direct'].values())<1e-5
    assert max(x['logError'] for x in T.values())<1e-7
    for t,v in A.items():
        assert abs(v['first'][0]-v['spin'][0]-v['netCharge'][0])<1e-9
        if (root/('transfer'+t+'.json')).exists():
            z=read('transfer'+t)
            assert abs(z['derivative'][0]-v['first'][0])<1e-10
            assert abs(z['reweighted'][str(z['source'])]['transfer'][0]-D['direct'][t]['spin'][0])<1e-10
    for i in [58,74,90,98,114]:
        b=D['changes'][str(i)]
        assert .18<b['spin'][0]<.26 and .75<b['below275'][0]/b['spin'][0]<1
    assert read('noise')['ideal']['error']<1e-11
    assert abs(3*pt.W[0]-pt.C*pt.W[1])<1e-10
    for item in ['74_30','114_30','90_34','114_40']:
        z=read('validate'+item);n,r=map(int,item.split('_'))
        a=np.array(z['original']);b=np.array(z['adjusted'])
        u=pt.patch(dict(u_par=a[:8],u_anti=a[8:16],cutoff=a[-1]),r,z['t'])
        np.testing.assert_allclose(b,np.r_[u['u_par'],u['u_anti'],a[16:]],atol=1e-20,rtol=1e-12)
        for mode in ['reverse','forward']:
            m=z[mode];assert m['gain'][0]>3*m['gain'][1] and m['ess']>.30
    assert read('other')['star74']['tests']['-1.5']['gain'][0]<0
    assert abs(read('transferrep114_37')['midpoint'][0][0])<.0003
    assert max(x['kohn'] for x in B)<1.e-10
    assert B[2]['n']==54 and B[2]['closed'] and abs(B[2]['mad']+.895929255681764)<1.e-12
    assert abs(read('cube54_30')['wide']['image'][0])<1.e-5
    g=read('gates');assert max(x['error'] for x in g['analytic'].values())<1e-8
    assert abs(g['analytic']['3']['value']-pt.gate3(np,1.))<1e-13
    assert len(read('fit'))==33 and len(read('probe'))==4
    print('Passed. Archive contains',len(list(root.glob('*.json'))),'JSON files.')
if __name__=='__main__':check()
