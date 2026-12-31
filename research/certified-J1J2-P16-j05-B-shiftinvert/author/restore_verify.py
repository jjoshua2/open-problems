import hashlib,json,pathlib,subprocess,sys
P=pathlib.Path(sys.argv[1] if len(sys.argv)>1 else '.').resolve()
A=P/'j05_B_shiftinvert_author';D=P/'j05_B_shiftinvert_design';B=P/'j05_B_shiftinvert_archive'/'prior'
for p,f in [(A,'SHA256SUMS'),(D,'SHA256SUMS'),(B,'PRIOR-SHA256SUMS')]:
 subprocess.run(['sha256sum','-c',f],cwd=p,check=True,stdout=subprocess.DEVNULL)
idx=json.loads((A/'iterate-index.json').read_text());assert len(idx)==9
for i,r in enumerate(idx,1):
 z=(A/f'q{i}.json').read_bytes();assert r['step']==i and hashlib.sha256(z).hexdigest()==r['sha256'] and len(json.loads(z))==92
assert hashlib.sha256((A/'candidate.json').read_bytes()).hexdigest()==(A/'QFREEZE.sha256').read_text().split()[0]
s=(D/'source.json').read_bytes();assert hashlib.sha1(b'blob '+str(len(s)).encode()+b'\0'+s).hexdigest()=='1ff73f41356f5c219b2a0cd36ac0d89149e4df12'
fidx=json.loads((B/'factor-index.json').read_text())
for r in fidx:
 if r['id'] not in ['B-C2','B-L1']:continue
 for t,x in r['files'].items():
  p=B/pathlib.Path(x['path']).name;d=p.read_bytes();assert len(d)==x['bytes'] and hashlib.sha256(d).hexdigest()==x['sha256']
rec=json.loads((B/'fetch-receipt.json').read_text())
for name,g,h,n,_ in rec:
 if name not in ['author/rows/B-L1.json','author/rows/B-C2.json']:continue
 z=(B/pathlib.Path(name).name).read_bytes();assert len(z)==n and hashlib.sha256(z).hexdigest()==h and hashlib.sha1(b'blob '+str(n).encode()+b'\0'+z).hexdigest()==g
assert hashlib.sha256((B/'SHA256SUMS').read_bytes()).hexdigest()=='6143025e5df2b31230f8b44c23199eff3e57e582ae4c7577dd50a225fc13485a'
assert hashlib.sha256((D/'parent-author.sha256').read_bytes()).hexdigest()=='6128689e876f70489f0debbc8541a29dcc30ee33a38ca0f0556301ac963f2b50'
assert hashlib.sha256((D/'parent-peer.sha256').read_bytes()).hexdigest()=='3a4b082136d313aabe70ec3b5816df05314a0822c3339cadc77cf20609835266'
assert len(json.loads((A/'assembly.json').read_text())['K'])==92
assert len(json.loads((A/'inverse.json').read_text())['D'])==92
print('All author/design/prior manifests, exact source and prior B factor/receipt bytes, nine actual integer vector hashes, candidate freeze and immutable parent bundle pins restored; no numerical replay.')
