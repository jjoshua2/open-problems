from pathlib import Path
from fractions import Fraction as F
import hashlib,json,subprocess
def sha(p):return hashlib.file_digest(open(p,'rb'),'sha256').hexdigest()
def verify(p,n,h):
 p=Path(p);assert sha(p/n)==h
 for line in open(p/n):
  d,f=line.strip().split(maxsplit=1);assert sha(p/f)==d,(p,f)
verify('/tmp/ap16_center_m4','SHA256SUMS','92d7bf7d10702c1f4466c8c49a74ac1d61c5b57e44ffb72a9e51f7d277c4c115')
verify('/tmp/ap16_m4_peer','SHA256SUMS','4c58f6b81d251b9fa1f49c8979d1de379526817f44752fe2873840c0b6e093f9')
verify('../ap16_coupled_residual','SHA256SUMS','95dd6fc4f8d74d1fef20d89de459784b9fdb62486107a305d6261755fd04ff41')
verify('../ap16_coupled_peer','FINAL.sha256','d03e5f9255858269848a72d1521c64650bfc2adb29db1540493d1ffee223445e')
assert subprocess.check_output(['git','hash-object','source-AP16.json']).decode().strip()=='54f057a69cddb4f83335aaa892a93ed674f05012'
a=json.load(open('../ap16_coupled_residual/optimization.json'))['candidate'];b=json.load(open('../ap16_coupled_peer/peer-pencil.json'))['new']
for k in ('coeff','N','M','S','E','V','upperTicks'):assert a[k]==b[k]
assert a['upperTicks']==-22579435442878
json.dump(dict(E=a['E'],upperTicks=a['upperTicks'],source='54f057a69cddb4f83335aaa892a93ed674f05012'),open('incumbent.json','w'),indent=2)
print('Actual physical source, centered M4 prior and independent exact incumbent manifests verified')
