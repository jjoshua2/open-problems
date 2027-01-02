from pathlib import Path as P
import hashlib,json,csv,io
from fractions import Fraction as F
T=P('/tmp')
def H(b):return hashlib.sha256(b).hexdigest()
def G(b):return hashlib.sha1(b'blob '+str(len(b)).encode()+b'\0'+b).hexdigest()
old=(T/'Molecule30-final-registry.md').read_bytes()
new=(T/'SC54-NaH-three-upper-registry.md').read_bytes()
assert H(new)=='8cc328007574d1490812b38d32dd653b9e402f045e9622a8ed2600bab228f252' and G(old)=='606d21940417bc55caeb41ce247fddc35f6001af'
assert new.startswith(old)
r=json.loads((T/'SC54-NaH-three-ROWS.json').read_bytes())
assert len(r)==3 and len({x['id']for x in r})==3
L=(T/'Molecule30-common-source-20270102/CURRENT-LOWER.csv').read_bytes()
assert G(L)=='e62e795968c0c28c730a4c78d1324512d4bb8c86'
lo={x['instance']:x for x in csv.DictReader(io.StringIO(L.decode()))}
def ids(b):
 return {l.split('|')[1].strip().strip(chr(96)).split()[0]for l in b.decode().splitlines()if l.startswith('| ') and '/'in l.split('|')[1]}
before,after=ids(old)&set(lo),ids(new)&set(lo)
assert len(before)==1377 and len(after)==1380 and after-before=={x['id']for x in r}
app=new[len(old):].decode()
rows=[[k.strip()for k in l.split('|')[1:-1]]for l in app.splitlines()if l.startswith(('| HEG3D/','| Molecule/'))]
assert len(rows)==3
for i,(v,x) in enumerate(zip(rows,r)):
 y=lo[x['id']];n=x['factor'];assert n==[54,54,2][i]==F(y['storage_per_physical_factor'])
 assert v[0]==x['id'] and F(v[1])==F(x['upper_physical']) and F(v[2])==F(x['upper_total'])==n*F(v[1])
 assert v[3]==x['method'] and F(v[4])==F(x['lower'])==F(y['physical_lower_exact'])<=F(v[1])
 assert F(y['storage_total_lower_exact'])==n*F(v[4])<=F(v[2])
 assert ('positive coverage only'in v[3])==(F(v[1])>0)==(i==0)
 assert 'historical-SC54-NaH-three-exact-upper-reconciliation-20270102/RESULT.md' in v[5]
 assert x['id'] not in before
 if i<2:
  b=(T/'HEG3D-six-first-upper-prospect'/(x['id'].split('/')[-1]+'.raw')).read_bytes()
  assert G(b)==x['source_git'];o=json.loads(b);assert o['instance_id']==x['id'] and o['n_sites']==n and o['params']['rs']==[2,5][i]
 print(x['id'],v[1],v[2],n)
P0=T/'SC54-NaH-three-archive-publish'
assert (P0/'ROWS.json').read_bytes()==(T/'SC54-NaH-three-ROWS.json').read_bytes()
for n,h in [('SC54-REVIEW.md','d66c914c59de2557b7c7a8625d36bfdcd76a555e8e6086a12b3942b122bb2c0a'),('NaH-REVIEW.md','719e1d9e79887ced4f85fcd4cb23062f940c4a7a60126b8309069bc277e2968e'),('SC54-ROWS.json','0c91a11450006b055e79e78d30d2d3185a138022bdee5d0742e6007594031cff'),('NaH-ROW.json','44bb34ddbb43a1e3f80d2c283fd97f0d21c694b3facf453cceaced6ea8fceb97')]:
 assert H((P0/n).read_bytes())==h
for i,x in enumerate(json.loads((P0/'SC54-ROWS.json').read_bytes())):
 v=r[i];assert x['id']==v['id'] and x['git']==v['source_git'] and all(F(x[k])==F(v[k]) for k in ('lower','upper_total','upper_physical'))
 assert F(x['upper_physical'])==min(map(F,x['candidate_upper_physical'].values()))
 assert x['method']=='projected_rs1'
x=json.loads((P0/'NaH-ROW.json').read_bytes());v=r[2]
assert x['id']==v['id'] and x['source_git']==v['source_git'] and F(x['upper_total'])==F(v['upper_total'])==F(x['original_total_trial_interval'][1]) and F(x['upper_physical'])==F(v['upper_physical']) and F(x['lower']['physical_lower_exact'])==F(v['lower'])
print('PASS prefix',len(old),len(new),'paired',len(before),len(after),H(old),H(new))
