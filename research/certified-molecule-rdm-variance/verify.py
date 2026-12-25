"""Self-contained local reproduction; --rebuild re-encloses every integral."""
import sys,subprocess,hashlib,json,numpy as np
from fractions import Fraction as F
from pathlib import Path
def blob(p):
 b=Path(p).read_bytes();return hashlib.sha1(b'blob '+str(len(b)).encode()+b'\0'+b).hexdigest()
assert blob('official.json')=='0c2806b7fed8abdf2bc1035bcc2701825f246def'
assert blob('6-311G.dat')=='76c5f21af27e24563504543d7abb3357de7c233c'
def atan(q,n):
 x=F(1,q);a=sum(((-1)**i*x**(2*i+1)/(2*i+1)for i in range(n)),F(0));b=a+(-1)**n*x**(2*n+1)/(2*n+1);return min(a,b),max(a,b)
u,v=atan(5,40);w,z=atan(239,14);lo=16*u-4*z;hi=16*v-4*w
from ival import PI
assert F(float(PI.l))<=lo<hi<=F(float(PI.h))
if '--rebuild' in sys.argv:
 for s in ('integrals.py','integrals_alt.py'):subprocess.run([sys.executable,s],check=True)
a=np.load('integrals.npz');b=np.load('integrals_alt.npz')
for name in ('S','H','V','En'):
 assert np.all(np.maximum(a[name+'l'],b[name+'l'])<=np.minimum(a[name+'h'],b[name+'h']))
print('PASS pinned official blobs, exact pi bracket, independent integral intersections',flush=True)
for s in ('exact_check.py','exact_variance.py'):subprocess.run([sys.executable,s],check=True)
r=json.load(open('exact_variance.json'));floor=min(F(x['lower_exact']) for x in r)
assert floor>=F(-15974641,200000)
print('PASS rigorous common lower endpoint',F(-15974641,200000),'Ha total, finite 6-311G only')
