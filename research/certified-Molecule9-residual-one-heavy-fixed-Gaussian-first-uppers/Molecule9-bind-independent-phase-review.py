import hashlib,json,sys
from pathlib import Path as P
def d(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def put(p,b):
 with p.open('xb') as f:f.write(b);f.flush()
 assert p.read_bytes()==b
l,phase,review_file,want=sys.argv[1:]
assert l in 'AB' and phase in ('GENERIC','TARGET') and len(want)==64
s=P('/tmp')/f'Molecule9-Lane{l}-actual-20270102';r=P('/tmp/Molecule9-root-native-20270102')/l
v=P(review_file).read_bytes();assert hashlib.sha256(v).hexdigest()==want
dst=(s if phase=='GENERIC' else r)/f'{phase}-REVIEW.md'
assert not dst.exists()
assert json.loads((r/f'{phase}-DISPOSITION.json').read_bytes())['status']=='PASS'
assert json.loads((r/f'{phase}-ACTOR-OBSERVED.json').read_bytes())['status']=='PASS'
put(dst,v)
rec=dict(status='PASS',lane=l,phase=phase.lower(),sha=d(dst),final_sha=d(s/f'{phase}-FINAL.sha256'),native_sha=d(r/f'{phase}-NATIVE.json'),root_receipt_sha=d((s if phase=='GENERIC' else r)/f'{phase}-root-receipt.json'),actor_sha=d(r/f'{phase}-ACTOR-OBSERVED.json'))
assert rec['sha']==want
o=r/f'{phase}-REVIEW-PIN.json';put(o,(json.dumps(rec,sort_keys=True,separators=(',',':'),ensure_ascii=True,allow_nan=False)+'\n').encode());print(d(o),rec)
