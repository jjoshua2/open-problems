from hashlib import sha1
from pathlib import Path
import json
# Named immutable prior source/input files; exact Git object bytes required.
def read(name,sha):
 data=Path(name).read_bytes()
 assert sha1(b'blob '+str(len(data)).encode()+b'\0'+data).hexdigest()==sha
 return json.loads(data)
g=read('original_ground.json','2c0995a3f89009f1d6f053e99bf0932460c862b2')['rows']
t=read('original_thermal.json','221f88536fed9856a420d6ae8cc9528d0e54bc99')
a=read('prior_inputs.json','e6c30d2a54381300ada08e7cd13baa8450b0e980')
m={(x['instance'],x.get('T','0')):x for x in g+t}
for x in a:
 p=m[(x['instance'],x.get('T','0'))]
 assert p['A']==x['A'] and p['C']==x['C']
 for y in x['rows']:
  z=next(z for z in p['rows']if z['k']==y['k'])
  assert y['prior']==z.get('joint',z.get('upper')) and y['prioroff']==z['offdiag_upper']
assert len(a)==154 and sum('square_26_'in x['instance']for x in a)==132
print('all154 parent moment/rank rows, actual132 subset PASS')
