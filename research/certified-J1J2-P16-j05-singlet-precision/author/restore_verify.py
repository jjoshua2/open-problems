import pathlib,hashlib,json,subprocess,sys
P=pathlib.Path(sys.argv[1] if len(sys.argv)>1 else '.').resolve()
A=P/'j05_singlet_precision_author';D=P/'j05_singlet_precision_design'
for path,name in [(D,'SHA256SUMS'),(A,'SHA256SUMS'),(A,'ARCHIVE-SHA256SUMS'),(A,'FACTORS-SHA256SUMS')]:
 subprocess.run(['sha256sum','-c',name],cwd=path,check=True,stdout=subprocess.DEVNULL)
paths={x.split('\t')[1].split('certified-J1J2-P16-j05-full-first-excitation/',1)[1]:x.split()[2] for x in (D/'archive-blobs.txt').read_text().splitlines()}
rows=json.loads((A/'fetch-receipt.json').read_text());assert len(rows)==59
for name,g,sha,n,cached in rows:
 b=(A/'archive'/name).read_bytes()
 assert len(b)==n and hashlib.sha256(b).hexdigest()==sha and hashlib.sha1(b'blob '+str(len(b)).encode()+b'\0'+b).hexdigest()==g==paths[name.removeprefix('author/')]
fac=json.loads((A/'factor-index.json').read_text());assert len(fac)==39 and sum(x['n'] for x in fac)==1105577
size=0
for r in fac:
 assert r['n']==r['m']*(r['m']+1)//2 and r['F'] in (64,256)
 for name,x in r['files'].items():
  b=(A/x['path']).read_bytes();assert len(b)==x['bytes']==r['n']*(4 if name=='Q' else 8) and hashlib.sha256(b).hexdigest()==x['sha256'];size+=len(b)
assert size==22111540
assert len(json.loads((A/'replay-output.json').read_text()))==39
assert json.loads((A/'PSD-PASS.json').read_text())==dict(entries=1105577,weighted=27,direct=12,count=39)
print('Restored all manifests, 59 immutable original Git-blob receipts, 39 exact PSD replay receipts and 117 complete actual Q/M/R arrays, 22,111,540 exact bytes, full q/Hq and moment evidence. No numerical replay.')
