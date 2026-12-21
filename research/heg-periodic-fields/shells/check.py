"""Regression checks on archived results. Run after replay or using committed data."""
from pathlib import Path
import json, numpy as np
folder=Path('shells/data')
def load(name):return json.loads((folder/(name+'.json')).read_text())
for path in folder.glob('*.json'):
    json.loads(path.read_text(),parse_constant=lambda token: (_ for _ in ()).throw(ValueError(token)))
for name,z in load('response').items():
    np.testing.assert_allclose(z['energy'][0],z['matrix'][0]+z['force'][0],atol=1.e-8)
    data=load(name)
    for key in ['old','tight']:
        a=data[key]
        np.testing.assert_allclose(a['beta'][0],a['Pscalar'][0]+a['image'][0]+a['imbalance'][0],atol=1.e-10)
    if name not in ['compact74','qdraw']:
        p=Path('order/data/resp'+name+'.json')
        if p.exists():
            prior=json.load(open(p))
            np.testing.assert_allclose(data['old']['beta'][0],prior['beta'],atol=1.e-9)
            np.testing.assert_allclose(data['model']['oldboth']['gain'],prior['fit']['both']['gain'],atol=1.e-6)
for name in ['star74','compact74','fresh26','direct74','hold74_30','panel74_20','panel26_30','panel42_30','panel42_20','panel26_20']:
    a=load('exterior'+name)
    b=load('pairedstar74') if name=='star74' else json.load(open('order/data/paired'+name+'.json'))
    np.testing.assert_allclose(a['all']['obs'],[b['measured2'],b['measured4']],atol=1.e-12)
    assert a['err']<1.e-8
for key in ['star74','panel26_20','panel42_20','panel74_20','fresh26','panel42_30','direct74']:
    v=load('tilt'+key)
    np.testing.assert_allclose(v['zero']['residual'],load('exterior'+key)['all']['gap'],atol=1.e-10)
    print(key,np.round(np.r_[100*np.array(v['full']['response']),v['full']['even'],v['half']['even'][0]*4,v['full']['minus']['ess']],5))
print('checks passed')
