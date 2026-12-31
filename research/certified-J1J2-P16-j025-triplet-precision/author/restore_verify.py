import hashlib,json,pathlib,subprocess,sys
p=pathlib.Path(sys.argv[1] if len(sys.argv)>1 else '.').resolve()
A=p/'j025_triplet_precision_author';D=p/'j025_triplet_precision_design'
def check_manifest(dirp,name):
 subprocess.run(['sha256sum','-c',name],cwd=dirp,check=True,stdout=subprocess.DEVNULL)
check_manifest(D,'SHA256SUMS');check_manifest(A,'SHA256SUMS');check_manifest(A,'ARCHIVE-SHA256SUMS')
rows=json.loads((A/'fetch-receipt.json').read_text())
paths={x.split('\t')[1].split('certified-J1J2-P16-j025-full-first-triplet/',1)[1]:x.split()[2] for x in (D/'archive-blobs.txt').read_text().splitlines()}
for name,gitid,sha,n in rows:
 b=(A/'archive'/name).read_bytes()
 assert len(b)==n and hashlib.sha256(b).hexdigest()==sha
 assert hashlib.sha1(b'blob '+str(len(b)).encode()+b'\0'+b).hexdigest()==gitid==paths[name]
assert len(rows)==67
assert len(json.loads((A/'replay-output.json').read_text()))==39
assert json.loads((A/'PSD-PASS.json').read_text())==dict(entries=1110210,weighted=27,direct=12,count=39)
print('All manifests, 67 archived raw Git-blob and SHA-256 receipts, 39 result receipts, exact full trial bytes and moment proof restored; no numerical replay.')
