#!/usr/bin/env python3
"""Package isolated synthetic diagnostic terminal receipts; no tracer/scientific execution."""
import pathlib,hashlib,io,json,tarfile,gzip,base64
T=pathlib.Path('/tmp');TAG='Impurity6-h5py-synthetic-descendant-diagnostic'
S=T/(TAG+'-20270102');N=T/(TAG+'-native-20270102');D=T/(TAG+'-publication-20270102')
def H(b):return hashlib.sha256(b).hexdigest()
def G(b):return hashlib.sha1(('blob '+str(len(b))+'\0').encode()+b).hexdigest()
def rb(p):assert p.is_file() and not p.is_symlink();return p.read_bytes()
def dump(o):return (json.dumps(o,sort_keys=True,indent=2)+'\n').encode()
files={}
def put(n,b):assert n not in files;files[n]=b
r=json.loads(rb(N/'NATIVE.json'));assert H(rb(N/'NATIVE.json'))=='ab334c5bd389a0cf647e277b55bec2082f6e11b5a35390e92d7b3274671d5fbb'
assert r['status']=='NONWIN' and r['native_exit']==1 and r['guard_stop']is None and not r['remaining_processes']
assert set(p.name for p in N.iterdir())==set(r['outputs'])|{'NATIVE.json'} and len(r['outputs'])==4
for p in sorted(N.iterdir()):
 b=rb(p)
 if p.name!='NATIVE.json':assert H(b)==r['outputs'][p.name]
 put('native/'+p.name,b)
assert set(p.name for p in S.iterdir())==set(r['inputs']) and len(r['inputs'])==3
refs={}
for p in sorted(S.iterdir()):
 b=rb(p);assert H(b)==r['inputs'][p.name]
 if p.name.endswith('.h5'):
  refs[p.name]={'sha256':H(b),'git':G(b),'bytes':len(b),'prior_archive_sha256':'c2cf7e8d2fe51248486bee848ff3ea19f7dc9c24025a8b36617674c0a634250a','prior_archive_path':'research/Impurity6-diagonal-Fock-first-upper-terminal-nonwin','prior_archive_member':'common/'+p.name}
 else:put('input/'+p.name,b)
assert len(refs)==2 and rb(N/'TRACE.log')==rb(N/'stdout.jsonl')==b''
for suffix in ['active-v1.py','hard-disabled-v1.py','root-active-v1.py','root-hard-disabled-v3.py']:
 p=T/(TAG+'-'+suffix);put('source/'+p.name,rb(p))
assert H(files['input/diagnostic.py'])==H(files['source/'+TAG+'-active-v1.py'])==r['inputs']['diagnostic.py'] and H(files['source/'+TAG+'-root-active-v1.py'])==r['wrapper_sha']
for p in sorted((D/'reviewer-originals').iterdir()):put('reviewer-originals/'+p.name,rb(p))
assert H(files['reviewer-originals/ACTUAL-TERMINAL-REVIEW.md'])=='994f1e4cc86e267339cdf8ab0374e0a10e9f8768152541f8b7428644fbd5fcab'
put('FIXTURE-REFERENCES.json',dump(refs));put('ARCHIVE.py',rb(D/'ARCHIVE.py'))
put('ARCHIVE-SHA256SUMS',''.join(H(b)+'  '+n+'\n'for n,b in sorted(files.items())).encode())
t=io.BytesIO()
with tarfile.open(fileobj=t,mode='w',format=tarfile.PAX_FORMAT)as z:
 for n,b in sorted(files.items()):
  i=tarfile.TarInfo(n);i.size=len(b);i.mode=0o644;i.mtime=0;i.uid=i.gid=0;i.uname=i.gname='';z.addfile(i,io.BytesIO(b))
b=gzip.compress(t.getvalue(),compresslevel=9,mtime=0)
with tarfile.open(fileobj=io.BytesIO(b),mode='r:gz')as z:
 assert len(z.getmembers())==len(files)
 for i in z.getmembers():assert i.isfile() and z.extractfile(i).read()==files[i.name]
(D/'evidence.tar.gz').write_bytes(b);a=base64.encodebytes(b);(D/'evidence.tar.gz.b64').write_bytes(a)
assert base64.b64decode(a)==b
(D/'ARCHIVE-INFO.json').write_bytes(dump({'archive_sha256':H(b),'archive_bytes':len(b),'members':len(files),'armor_sha256':H(a),'armor_bytes':len(a),'armor_git':G(a),'native_sha256':H(rb(N/'NATIVE.json'))}))
for n in ['FIXTURE-REFERENCES.json','ARCHIVE-SHA256SUMS']:(D/n).write_bytes(files[n])
print(H(b),len(b),len(files),H(a),len(a))
