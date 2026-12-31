import pathlib,hashlib,json,subprocess,sys,numpy as np
P=pathlib.Path(sys.argv[1] if len(sys.argv)>1 else '.').resolve()
A=P/'tfi_P36_overlap_author';D=P/'tfi_P36_overlap_design';E=P/'tfi_P36_overlap_archive'/'encoded'
M=json.loads((E/'encoding.json').read_text())
for r in M:
 width=r['width'];name=r['file'];p=E/name;b=p.read_bytes()
 assert len(b)==r['bytes'] and hashlib.sha256(b).hexdigest()==r['encoded_sha']
 a=np.frombuffer(b,dtype=np.uint8).reshape(width,-1).T.copy().reshape(-1).view(f'<u{width}').reshape(r['shape'])
 for axis in reversed(r['difference_axes']):a=np.cumsum(a,axis=axis,dtype=a.dtype)
 if r['subtract_base']:a=np.add(a,np.fromfile(A/r['subtract_base'],dtype=a.dtype).reshape(r['shape']),dtype=a.dtype)
 raw=np.ascontiguousarray(a).tobytes();assert len(raw)==r['bytes'] and hashlib.sha256(raw).hexdigest()==r['raw_sha']
 (A/name).write_bytes(raw)
for p in (A,D):subprocess.run(['sha256sum','-c','SHA256SUMS'],cwd=p,check=True,stdout=subprocess.DEVNULL)
assert hashlib.sha256((D/'parent-author.sha256').read_bytes()).hexdigest()=='a7e6f16485c75dfdaf45270465bb54b3edfde8000642f3d1d8eba3e3e659640c'
assert hashlib.sha256((D/'parent-peer.sha256').read_bytes()).hexdigest()=='9991a6f344b8abe249a57f8df94d12b73236abde67508471532bb90e8e8349c6'
assert hashlib.sha256((D/'parent-archive.sha256').read_bytes()).hexdigest()=='5df1d81825390b1e35ecd30fe31018aaa548f7b9795f31fb717cce2f6d3bc330'
print('Restored all eight full raw binary banks byte-identically, original manifests, all proof/source receipts, immutable parent archive identity. No new numerical replay.')
