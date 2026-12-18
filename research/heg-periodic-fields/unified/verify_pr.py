from bank import *
import evaluator3
from hashlib import sha256
from urllib.request import urlopen
for r,sha in {
 60:'e7089dc86a8fa8a240cc583a816afb32cf899cfac0466541b9391410e615b530',
 70:'f3a3821f48654965378f53f2b563ebbf1e907f13bed7d9c9ff3452c398753a54',
 80:'ddd738829a4620fe669e9bd8f69525abc85b6b53e6f094bdf2521e1d5312fce1'}.items():
    path=Path(f'../rev{r}.npz')
    url=f'https://raw.githubusercontent.com/jjoshua2/open-problems/c1af60376eccc0a25cd740f0380b469383544694/qmbl-heg3d-periodic-fields/states/sc_14_P_7_7_{r}/params.npz'
    data=path.read_bytes() if path.exists() else urlopen(url,timeout=60).read()
    assert sha256(data).hexdigest()==sha
    if not path.exists():path.write_bytes(data)
    p=evaluator3.params_for(dict(model='HEG3D',lattice='sc',params=dict(rs=r,N_up=7,N_dn=7)))
    for key,x in np.load(path).items():
        np.testing.assert_allclose(x,p[key],atol=1e-12,rtol=1e-14)
        print(r,key,np.max(abs(x-p[key])))
