import pathlib,hashlib,json,subprocess,sys,numpy as np
P=pathlib.Path(sys.argv[1]).resolve();Prior=pathlib.Path(sys.argv[2]).resolve()
A=P/'tfi_P36_overlap_joint_author';D=P/'tfi_P36_overlap_joint_design';E=P/'tfi_P36_overlap_joint_archive'/'patches'
assert hashlib.sha256((Prior/'SHA256SUMS').read_bytes()).hexdigest()=='71b4970472ec54051fea563438a40c2ec0710bfe9186456b145e8c6fc2cdc18d'
for r in json.loads((E/'mapping.json').read_text()):
 name=r['file'];w=r['width'];p=Prior/name
 assert hashlib.sha256(p.read_bytes()).hexdigest()==r['old_sha']
 z=np.fromfile(p,dtype=f'<u{w}');assert len(z)==r['count']
 i=E/(name+'.index');v=E/(name+'.values')
 assert hashlib.sha256(i.read_bytes()).hexdigest()==r['index_sha'] and hashlib.sha256(v.read_bytes()).hexdigest()==r['values_sha']
 idx=np.fromfile(i,dtype='<u4');val=np.fromfile(v,dtype=f'<u{w}')
 assert len(idx)==len(val)==r['changed']
 if len(idx):assert np.all(idx[1:]>idx[:-1]) and idx[-1]<len(z) and np.all(z[idx]!=val)
 z[idx]=val;raw=z.tobytes();assert hashlib.sha256(raw).hexdigest()==r['new_sha'];(A/name).write_bytes(raw)
for p in (A,D):subprocess.run(['sha256sum','-c','SHA256SUMS'],cwd=p,check=True,stdout=subprocess.DEVNULL)
assert hashlib.sha256((D/'parent-archive.sha256').read_bytes()).hexdigest()=='d1d7506e67debb6043e19c159bd8b88e1ce9b7894d44a9c6b8007d99a6d2f896'
assert (A/'joint-costs.bin').stat().st_size==8192*8 and (A/'joint-terms.bin').stat().st_size==8192*20*8
print('Full new cost, A³ and predecessor raw banks restored byte-identically against exact old bank SHA. All8192×20 actual directed terms, original author/design manifests and immutable parent archive identity verified. No re-solve/replay.')
