import hashlib,json,pathlib,subprocess,sys
P=pathlib.Path(sys.argv[1] if len(sys.argv)>1 else '.').resolve()
A=P/'tfi_P36_cylinder_author';D=P/'tfi_P36_cylinder_design'
for p in (A,D):subprocess.run(['sha256sum','-c','SHA256SUMS'],cwd=p,check=True,stdout=subprocess.DEVNULL)
def gh(x):return hashlib.sha1(b'blob '+str(len(x)).encode()+b'\0'+x).hexdigest()
assert gh((D/'source.json').read_bytes())=='1bfdcf3b4ac868aef796ad7515c941226dca4a6b'
blobs={x.rsplit('/',1)[1]:x.split()[2] for x in (D/'archive-blobs.txt').read_text().splitlines() if 'proofs.tar.gz.part' in x}
parts=json.loads((A/'fetch-receipt.json').read_text());assert len(parts)==10
old=hashlib.sha256()
for name,h,n,sha in sorted(parts):
 z=(A/name).read_bytes();assert gh(z)==h==blobs[name] and len(z)==n and hashlib.sha256(z).hexdigest()==sha;old.update(z)
assert old.hexdigest()==hashlib.sha256((A/'parent.tar.gz').read_bytes()).hexdigest()=='7d80c7d0d033ca47d80be01425716d4f77a74598a9f36098ddf983f5ae85793b'
assert hashlib.sha256((A/'parent_clusters.py').read_bytes()).hexdigest()=='3a34fe115426f3ad8725b73a681952e784c39e734bfd5d00fc4772b3ec5340b8'
assert hashlib.sha256((A/'parent_square_witnesses.json').read_bytes()).hexdigest()=='b44c023bba524a1e0080debe190f13e05ec799f1a2d3a70fc3b9acffa169ff9a'
r=dict(x.split('\t') for x in (A/'proof.tsv').read_text().splitlines());n=int(r['orbits'])
assert n==355684 and int(r['physical'])==16777216 and int(r['links'])==8536416 and int(r['failed_target_rows'])==0
assert (A/'orbits.bin').stat().st_size==6*n and (A/'q.bin').stat().st_size==8*n and (A/'rows.bin').stat().st_size==16*n
assert hashlib.sha256((A/'q.bin').read_bytes()).hexdigest()==(A/'QFREEZE.sha256').read_text().split()[0]
assert json.loads((A/'result.json').read_text())['site_lower']=='-30854099/9600000'
print('All author/design SHA manifests, ten immutable original parent parts and concatenated archive, source/witness bytes, full orbit/q/128-bit row bank and final exact receipts restored. No numerical replay.')
