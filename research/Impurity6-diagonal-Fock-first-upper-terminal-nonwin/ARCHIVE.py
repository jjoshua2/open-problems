#!/usr/bin/env python3
"""Archive terminal Impurity6 custody without HDF parsing or any scientific replay."""
import pathlib,hashlib,json,tarfile,io,gzip,base64,re
T=pathlib.Path('/tmp');TAG='Impurity6-diagonal-Fock';D=T/'Impurity6-terminal-publication-20270102'
C=T/(TAG+'-common-source-20270102');A=T/(TAG+'-LaneA-actual-20270102');X=T/(TAG+'-source-activation-20270102');N=T/(TAG+'-LaneA-native-20270102')
CM=T/(TAG+'-common-source-20270102-manifest.sha256')
def H(b):return hashlib.sha256(b).hexdigest()
def G(b):return hashlib.sha1(('blob '+str(len(b))+'\0').encode()+b).hexdigest()
def J(b):return json.loads(b)
def dump(o):return (json.dumps(o,sort_keys=True,indent=2)+'\n').encode()
def rb(p):assert p.is_file() and not p.is_symlink();return p.read_bytes()
def manifest(b):
 d={}
 for l in b.decode().splitlines():
  h,n=l.split('  ');assert re.fullmatch('[0-9a-f]{64}',h) and pathlib.Path(n).name==n and n not in d;d[n]=h
 return d
def put(name,b):
 assert name not in files and not name.startswith('/') and '..' not in pathlib.PurePosixPath(name).parts
 files[name]=b
D.mkdir(exist_ok=False);files={}
assert H(rb(T/'Impurity6-diagonal-Fock-LaneA-terminal-independent-review-2027-01-02.md'))=='b187df9fd6e62f11f57d656a4b9da26634a720ce40023bc7c95537777e02a891'
assert H(rb(T/'Impurity6-LaneB-independent-actual-target-audit-source-only.py'))=='3e4f07581b78810df357cfffb2a6fac55da60f0de38b0b4a0d01e8ddbd883976'
cm=rb(CM);m=manifest(cm);assert len(m)==57 and set(m)=={p.name for p in C.iterdir()} and H(cm)=='411061a9bdfd6ec158a91b9e2748493bf41dd459c0a899cd1199fca9918e81ff'
audit=J(rb(C/'POSTCLAIM-AUDIT.json'))
refs={}
for r,ar in zip(audit['rows'],audit['source_archive_digest_receipts']):
 i=r['index'];role=f'HDF-{i}.h5';assert i==ar['i'];refs[role]={'bytes':r['hdf_bytes'],'sha256':r['hdf_sha'],'git':r['hdf_git'],'official_repo':'quantum-many-body-leaderboard/quantum-many-body-leaderboard','official_path':r['hdf_path'],'official_old_pin':audit['official_old_pin'],'official_main':audit['official_main'],'historical_repo':'jjoshua2/open-problems','historical_path_parent':str(pathlib.PurePosixPath(r['prior_result_path']).parent),'archive_parts':ar['parts'],'archive_full':ar['full']}
for n,h in sorted(m.items()):
 b=rb(C/n);assert H(b)==h and rb(A/n)==b
 if n in refs:
  assert refs[n]['bytes']==len(b) and refs[n]['sha256']==h and refs[n]['git']==G(b)
 else:put('common/'+n,b)
put('COMMON57.sha256',cm);put('EXTERNAL-HDF-RAW-REFERENCES.json',dump(refs))
stage={p.name:H(rb(p))for p in A.iterdir()};assert len(stage)==62 and set(stage)-set(m)=={'AUTH.json','OWNERSHIP.json','PRELOCK.sha256','SOURCE-REVIEW.md','checker.py'}
pre=manifest(rb(A/'PRELOCK.sha256'));assert len(pre)==60 and set(pre)==set(stage)-{'AUTH.json','PRELOCK.sha256'} and all(stage[k]==h for k,h in pre.items())
assert not any(n.startswith('GENERIC')or n.startswith('TARGET')or n.startswith('ROW-')for n in stage)
for n in sorted(set(stage)-set(m)):put('A-overlay/'+n,rb(A/n))
put('A-TERMINAL62.sha256',''.join(h+'  '+n+'\n'for n,h in sorted(stage.items())).encode())
for base,label in [(X,'source-activation'),(N,'A-native')]:
 for p in sorted(base.iterdir()):put(label+'/'+p.name,rb(p))
assert 'source-activation/RELEASE-A.json'in files and 'source-activation/RELEASE-B.json'not in files
nat=J(rb(N/'NATIVE.json'));assert nat['status']=='NONWIN' and nat['native_exit']==-9 and nat['guard_stop']=="RuntimeError('unexpected native descendant')" and nat['remaining_processes']==[] and nat['residue_observed']
assert rb(N/'native.stdout')==rb(N/'native.stderr')==b''
for p in [
 T/(TAG+'-COMMON-CLOCK.json'),T/(TAG+'-LaneA-native-config.json'),
 *sorted(T.glob(TAG+'-*-hard-disabled-v*.py')),
 *sorted(T.glob(TAG+'-*-active-v1.py')),
 *sorted(T.glob(TAG+'-*.diff')),
 *sorted(T.glob(TAG+'-*-contract-*.md')),
 *sorted(T.glob(TAG+'-*-review-*.md')),
 T/(TAG+'-raw-HDF-host-materialization-builder-2027-01-02.py'),
 *sorted(T.glob('Impurity6-A-independent-actual-audit*')),
 *sorted(T.glob('Impurity6-LaneB-independent-actual-target-audit-source-only.py')),
 *sorted(T.glob('Impurity6-terminal-independent-*')),
 *sorted(T.glob('Impurity6-archival-synthetic-independent-review.md'))
]:
 if p.is_file() and 'sources/'+p.name not in files:put('sources/'+p.name,rb(p))
for p in sorted((T/'Impurity6-h5py-dependency-20270102/h5py-3.15.1.dist-info').iterdir()):
 if p.is_file():put('installed-h5py-metadata/'+p.name,rb(p))
assert 'sources/Impurity6-diagonal-Fock-LaneA-terminal-independent-review-2027-01-02.md' in files
put('ARCHIVE.py',rb(pathlib.Path(__file__)))
put('ARCHIVE-SHA256SUMS',''.join(H(b)+'  '+n+'\n'for n,b in sorted(files.items())).encode())
tar=io.BytesIO()
with tarfile.open(fileobj=tar,mode='w',format=tarfile.PAX_FORMAT)as t:
 for n,b in sorted(files.items()):
  ti=tarfile.TarInfo(n);ti.size=len(b);ti.mode=0o644;ti.uid=ti.gid=0;ti.mtime=0;ti.uname=ti.gname='';t.addfile(ti,io.BytesIO(b))
z=gzip.compress(tar.getvalue(),compresslevel=9,mtime=0)
with tarfile.open(fileobj=io.BytesIO(z),mode='r:gz')as t:
 assert len(t.getmembers())==len(files)
 for mi in t.getmembers():assert mi.isfile() and t.extractfile(mi).read()==files[mi.name]
(D/'evidence.tar.gz').write_bytes(z)
armor=base64.encodebytes(z);parts=[]
for i in range(0,len(armor),450000):
 # split arbitrary bytes, exact concatenate before decoding
 n=f'evidence.tar.gz.b64.part{len(parts)+1:02d}';b=armor[i:i+450000];(D/n).write_bytes(b);parts.append({'name':n,'bytes':len(b),'sha256':H(b),'git':G(b)})
assert base64.b64decode(b''.join(rb(D/x['name'])for x in parts))==z
(D/'ARMOR-PARTS.json').write_bytes(dump({'parts':parts,'armor_sha256':H(armor),'archive_sha256':H(z),'archive_bytes':len(z),'combine':'cat evidence.tar.gz.b64.part* | base64 -d > evidence.tar.gz'}))
(D/'ARCHIVE-SHA256SUMS').write_bytes(files['ARCHIVE-SHA256SUMS']);(D/'EXTERNAL-HDF-RAW-REFERENCES.json').write_bytes(files['EXTERNAL-HDF-RAW-REFERENCES.json'])
(D/'ARCHIVE-INFO.json').write_bytes(dump({'archive_sha256':H(z),'archive_bytes':len(z),'members':len(files),'common_roles':57,'external_opaque_target_HDF_roles':6,'terminal_lane_A_roles':62,'lane_B_released':False,'native_receipt_sha256':H(rb(N/'NATIVE.json')),'common_manifest_sha256':H(cm)}))
print(json.dumps({'archive':H(z),'bytes':len(z),'members':len(files),'parts':len(parts),'native':H(rb(N/'NATIVE.json'))},sort_keys=True))
