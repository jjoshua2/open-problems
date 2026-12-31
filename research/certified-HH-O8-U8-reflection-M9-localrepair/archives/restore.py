import sys,struct,hashlib,json
from pathlib import Path
old,a,b,p=map(Path,sys.argv[1:])
d=json.loads(p.read_text())
def sha(x):return hashlib.sha256(x).hexdigest()
q=bytearray((old/'q.bin').read_bytes());r=(old/'rows.txt').read_bytes()
assert sha(q)==d['old_q'] and sha(r)==d['old_rows']
for j,v in d['q_patch']:struct.pack_into('<q',q,j*8,v)
rs=r.decode().splitlines()
for j,v in d['row_patch']:rs[j]=v
r=('\n'.join(rs)+'\n').encode();assert sha(q)==d['new_q'] and sha(r)==d['new_rows']
(a/'q.bin').write_bytes(q);(a/'rows.txt').write_bytes(r);(b/'independent-q.bin').write_bytes(q);(b/'independent-rows.txt').write_bytes(r)
