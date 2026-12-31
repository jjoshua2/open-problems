import sys,json,hashlib
from pathlib import Path
old,a,p,patch=map(Path,sys.argv[1:]);d=json.loads(patch.read_text())
sha=lambda x:hashlib.sha256(x).hexdigest()
x=bytearray(old.read_bytes());assert sha(x)==d['old']
(a/'proof/old-rows.i128le.bin').write_bytes(x);(p/'old-rows.i128le.bin').write_bytes(x)
for i,v in d['entries']:x[i*16:i*16+16]=v.to_bytes(16,'little',signed=True)
assert sha(x)==d['new'];(a/'proof/new-rows.i128le.bin').write_bytes(x);(p/'new-rows.i128le.bin').write_bytes(x)
for n in ['q-new.i32le.bin','q-new-canonical.i32le.bin']:(p/n).write_bytes((a/'proof'/n).read_bytes())
