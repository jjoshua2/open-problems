"""Reconcile numeric vs decimal-string JSON SHA-256 from original immutable P12 q chunks."""
from pathlib import Path
import sys,json,hashlib,base64
d=Path(sys.argv[1]); m=json.loads((d/'final-q-manifest.json').read_bytes())
sha=lambda x:hashlib.sha256(x).hexdigest()
chunks=[]
for c in m['chunks']:
    b=(d / f"{c['i']:02d}.b64").read_bytes()
    assert len(b)==c['chars']
    assert hashlib.sha1(b'blob '+str(len(b)).encode()+b'\0'+b).hexdigest()==c['sha']
    chunks.append(b)
s=b''.join(chunks); assert sha(s)==m['base64SHA256']
packed=base64.b64decode(s,validate=True); assert len(packed)==m['bytes']
assert sha(packed)=='6b2919c177a6795e2c90c48621e8ff4c9e74d81bf66382e1c1e470917fe20f31'
q=[]; prev=v=shift=0; reencode=bytearray()
for byte in packed:
    v|=(byte&127)<<shift
    if byte&128: shift+=7; continue
    delta=-(v//2)-1 if v%2 else v//2
    prev+=delta; assert prev>0; q.append(prev)
    n=2*delta if delta>=0 else -2*delta-1
    while n>=128: reencode.append((n&127)|128);n>>=7
    reencode.append(n);v=shift=0
assert shift==0 and v==0 and len(q)==m['canonicalCount']
assert packed==reencode
enc=lambda x:json.dumps(x,separators=(',',':'),ensure_ascii=True).encode()
numeric=sha(enc(q)); strings=sha(enc(list(map(str,q))))
assert numeric=='33cf038abd1b1304c2c5e4d8a43dc4b9bc9ccbe3a650c9fb74fab22ab3be746a'
assert strings==m['canonicalJSONSHA256']
print(json.dumps(dict(chunk_count=len(chunks),base64_sha256=sha(s),packed_sha256=sha(packed),count=len(q),min=min(q),max=max(q),reencode_matches=True,numeric_json_sha256=numeric,decimal_string_json_sha256=strings,archived_manifest_matches=True),indent=2))
