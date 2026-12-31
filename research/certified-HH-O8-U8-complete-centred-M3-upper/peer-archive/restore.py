import hashlib,sys,json,shutil,subprocess
from pathlib import Path
def sha(p):
 h=hashlib.sha256()
 with p.open('rb') as f:
  for b in iter(lambda:f.read(1<<20),b''):h.update(b)
 return h.hexdigest()
A,P=map(Path,sys.argv[1:]);m=json.load(open(Path(__file__).with_name('BANK_MAP.json')))
assert sha(A/'SHA256SUMS')==m['author_manifest_sha256']
assert sha(P/'SHA256SUMS')==m['peer_manifest_sha256']
for b in m['banks']:
 a=A/b['author_path']; p=P/b['peer_path']
 assert a.stat().st_size==b['bytes'] and sha(a)==b['sha256']
 shutil.copyfile(a,p)
 assert p.stat().st_size==b['bytes'] and sha(p)==b['sha256']
 print('restored',p.name,b['bytes'],b['sha256'])
subprocess.run(['sha256sum','-c','SHA256SUMS'],cwd=P,check=True)
