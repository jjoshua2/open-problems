"""Verify source weights for PR 65 before using the parent combined state."""
from common import *
from hashlib import sha256
from urllib.request import urlopen
f=Path('../p65.npz')
url='https://raw.githubusercontent.com/jjoshua2/open-problems/7543e55860311e3ba832104848b0c0a08291129f/qmbl-heg3d-periodic-fields/states/sc_14_P_7_7_90/params.npz'
data=f.read_bytes() if f.exists() else urlopen(url,timeout=60).read()
assert sha256(data).hexdigest()=='1872b182316af84a5cf4d03b1dd7524a080ddc7f6d36b5c0de3e07c1f8bdd2ad'
if not f.exists():f.write_bytes(data)
z=np.load(f)
g,c,o,s=init('14_90')
for key,x in [('base',g.p),('correction',forecast(14,90)['primary']),('spectrum',s[:2])]:
    np.testing.assert_array_equal(z[key],x)
    print(key,'verified')
import evaluator3
f=Path('../revision.npz')
url='https://raw.githubusercontent.com/jjoshua2/open-problems/c1af60376eccc0a25cd740f0380b469383544694/qmbl-heg3d-periodic-fields/states/sc_14_P_7_7_90/params.npz'
data=f.read_bytes() if f.exists() else urlopen(url,timeout=60).read()
assert sha256(data).hexdigest()=='403f13bc59438170738c05790d1643cf50b8ab53369fe896ad147f2b76209281'
if not f.exists():f.write_bytes(data)
z=np.load(f)
instance=dict(model='HEG3D',lattice='sc',params=dict(rs=90,N_up=7,N_dn=7))
p=evaluator3.params_for(instance)
for key in z:
    np.testing.assert_allclose(z[key],p[key],atol=1e-12,rtol=1e-14)
    print(key,'revision max absolute error',abs(z[key]-p[key]).max())
