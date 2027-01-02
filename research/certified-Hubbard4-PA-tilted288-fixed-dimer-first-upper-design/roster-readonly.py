from pathlib import Path
import json,csv,hashlib
from fractions import Fraction as F
p=Path(__file__).parent
def sha(b):return hashlib.sha256(b).hexdigest()
def git(b):return hashlib.sha1(b'blob '+str(len(b)).encode()+b'\0'+b).hexdigest()
u=Path('/tmp/Atom22-final-upper-registry.md').read_bytes(); l=Path('/tmp/P8-Craig-odd-response-LaneA-actual-20270102/CURRENT-LOWER.csv').read_bytes()
assert git(u)=='9a6cc91d9d9adce6cc6cd8c01b0ff0920d280092' and git(l)=='e62e795968c0c28c730a4c78d1324512d4bb8c86'
up={s.split('|')[1].strip() for s in u.decode().splitlines() if s.startswith('| Hubbard/')}
lo={r['instance']:r for r in csv.DictReader(l.decode().splitlines())}
out=[]
for n in ['square_256_PA_107_8_t12','square_288_P_120_2','square_288_P_120_4','square_288_P_120_6']:
 a=(p/(n+'.main.json')).read_bytes();assert a==(p/(n+'.pin.json')).read_bytes()==(p/(n+'.old.json')).read_bytes()
 j=json.loads(a,parse_float=F);N=j['n_sites'];q=j['params'];i=j['instance_id']
 assert i=='Hubbard/'+n and i not in up and j['model']=='Hubbard' and j['lattice']=='square'
 assert type(N)is int and type(q['Nf'])is int and type(q['U'])is int and 0<q['Nf']<N//2 and q['U']>0
 if N==256:
  assert set(j)=={'model','lattice','n_sites','boundary','params','instance_id','rows','coverage','corrections'} and j['boundary']=='PA' and q=={'Nf':107,'U':8,'t1':1,'t2':F(-1,4)}
  shape={'kind':'rect','Lx':16,'Ly':16,'axes':'PA'}
 else:
  assert N==288 and set(j)=={'model','lattice','n_sites','boundary','params','instance_id','rows','coverage'} and j['boundary']=='P' and q=={'Nf':120,'U':int(n.rsplit('_',1)[1])}
  shape={'kind':'tilted','T1':[12,12],'T2':[-12,12],'axes':'PP'}
 assert all(isinstance(j[k],list) for k in ('rows','coverage')) and ('corrections' not in j or isinstance(j['corrections'],list))
 r=lo[i];assert F(r['storage_per_physical_factor'])==N and F(r['storage_total_lower_exact'])==N*F(r['physical_lower_exact'])
 out.append(dict(id=i,source_git=git(a),source_sha=sha(a),source_bytes=len(a),source_keys=sorted(j),params_keys=sorted(q),N=N,Nf=q['Nf'],U=str(q['U']),t1=str(q.get('t1',1)),t2=str(q.get('t2',0)),V1='0',V2='0',boundary=j['boundary'],shape=shape,active_lower=r['physical_lower_exact'],raw_lower=r['storage_total_lower_exact'],factor=N,lower_proof=r['proof_key']))
print(json.dumps(dict(status='SOURCE-ONLY',rows=out),sort_keys=True,indent=2))
