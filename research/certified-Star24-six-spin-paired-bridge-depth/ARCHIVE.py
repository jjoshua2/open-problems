#!/usr/bin/env python3
"""Archive the actual dual verified Star24 proof; no proof reexecution."""
import pathlib,hashlib,json,tarfile,io,gzip,base64,re
T=pathlib.Path('/tmp');TAG='Star24-six-spin-paired-bridge-depth';D=T/(TAG+'-publication-20270102')
C=T/(TAG+'-common-source-20270102');X=T/(TAG+'-source-activation-20270102');CM=T/(TAG+'-common-source-manifest.sha256')
def H(b):return hashlib.sha256(b).hexdigest()
def G(b):return hashlib.sha1(('blob '+str(len(b))+'\0').encode()+b).hexdigest()
def j(b):return json.loads(b)
def dump(o):return (json.dumps(o,sort_keys=True,indent=2)+'\n').encode()
def rb(p):assert p.is_file() and not p.is_symlink();return p.read_bytes()
def manifest(b):
 d={}
 for l in b.decode().splitlines():
  h,n=l.split('  ');assert re.fullmatch('[0-9a-f]{64}',h) and pathlib.Path(n).name==n and n not in d;d[n]=h
 return d
files={}
def put(n,b):
 assert n not in files and not n.startswith('/') and '..' not in pathlib.PurePosixPath(n).parts
 files[n]=b
cm=rb(CM);m=manifest(cm);assert len(m)==13 and set(m)=={p.name for p in C.iterdir()} and H(cm)=='07c7bc511dba17cb3015086a31183485d5612f92d79b2df0348124bc72d03d35'
for n,h in sorted(m.items()):
 b=rb(C/n);assert H(b)==h;put('common/'+n,b)
put('COMMON13.sha256',cm)
cross=j(rb(D/'CROSSCOMPARE.json'));assert cross['status']=='PASS'
for l in 'AB':
 A=T/(TAG+'-Lane'+l+'-actual-20270102');N=T/(TAG+'-Lane'+l+'-native-20270102')
 stage={p.name:H(rb(p))for p in A.iterdir()}
 assert len(stage)==20 and set(stage)-set(m)=={'AUTH.json','OWNERSHIP.json','PRELOCK.sha256','SOURCE-REVIEW.md','checker.py','GENERIC.json','TARGET.json'} and all(stage[k]==v for k,v in m.items())
 pre=manifest(rb(A/'PRELOCK.sha256'));assert len(pre)==16 and set(pre)==set(stage)-{'AUTH.json','PRELOCK.sha256','GENERIC.json','TARGET.json'} and all(stage[k]==h for k,h in pre.items())
 for n in sorted(set(stage)-set(m)):put(l+'-overlay/'+n,rb(A/n))
 put(l+'-FINAL20.sha256',''.join(h+'  '+n+'\n'for n,h in sorted(stage.items())).encode())
 for p in sorted(N.iterdir()):put(l+'-native/'+p.name,rb(p))
 r=j(rb(N/'NATIVE.json'));assert r['native_exit']==0 and r['guard_stop']is None and not r['remaining_processes']
 match=next(x for x in cross['native']if x['lane']==l)
 assert H(rb(N/'NATIVE.json'))==match['native_sha'] and stage['TARGET.json']==match['target_sha'] and stage['GENERIC.json']==match['generic_sha']
for p in sorted(X.iterdir()):put('source-activation/'+p.name,rb(p))
assert 'source-activation/RELEASE-A.json' in files and 'source-activation/RELEASE-B.json' in files
for p in sorted(T.glob(TAG+'-*.py'))+sorted(T.glob(TAG+'-*.md'))+sorted(T.glob(TAG+'-Lane*-native-config.json')):
 if p.is_file():put('sources/'+p.name,rb(p))
for p in sorted((D/'reviewer-originals').iterdir()):put('reviewer-originals/'+p.name,rb(p))
for k,v in [('Star24-six-spin-paired-bridge-depth-LaneA-independent-actual-audit-PASS-2027-01-02.md','858f34c595565ed115afa924545391412807d19db4b5af6a35810fc9e59e37f6'),('Star24-six-spin-paired-bridge-depth-LaneB-actual-independent-review-2027-01-02.md','4e55d8d9247fb6375d771882d0e363c35206e47c2c2d7da432452a95313010c6'),('Star24-six-spin-paired-bridge-depth-LaneA-independent-actual-audit-source-only.py','5858151ec44621ccce718f057c4517dbce030f58f5c00dc8902bca21185c843c'),('Star24-six-spin-paired-bridge-depth-LaneA-independent-actual-audit.log','08f39ea239db116ecba6dc2d956314d246ecb6b0325db62888b8bd28194f2d81'),('Star24-six-spin-paired-bridge-depth-LaneB-independent-actual-audit-v2-2027-01-02.py','889cd0f7b134a3e0eab8d9a10e72ea6f9aaa2eb0409baaedf9d93dc0ff1bb04d')]:
 assert H(files['reviewer-originals/'+k])==v
for n in ['CROSSCOMPARE.py','CROSSCOMPARE.json','ARCHIVE.py']:put(n,rb(D/n))
put('ARCHIVE-SHA256SUMS',''.join(H(b)+'  '+n+'\n'for n,b in sorted(files.items())).encode())
tar=io.BytesIO()
with tarfile.open(fileobj=tar,mode='w',format=tarfile.PAX_FORMAT)as t:
 for n,b in sorted(files.items()):
  ti=tarfile.TarInfo(n);ti.size=len(b);ti.mode=0o644;ti.uid=ti.gid=0;ti.mtime=0;ti.uname=ti.gname='';t.addfile(ti,io.BytesIO(b))
z=gzip.compress(tar.getvalue(),compresslevel=9,mtime=0)
with tarfile.open(fileobj=io.BytesIO(z),mode='r:gz')as t:
 assert len(t.getmembers())==len(files)
 for mi in t.getmembers():assert mi.isfile() and t.extractfile(mi).read()==files[mi.name]
(D/'evidence.tar.gz').write_bytes(z);armor=base64.encodebytes(z);parts=[]
for i in range(0,len(armor),450000):
 n=f'evidence.tar.gz.b64.part{len(parts)+1:02d}';b=armor[i:i+450000];(D/n).write_bytes(b);parts.append({'name':n,'bytes':len(b),'sha256':H(b),'git':G(b)})
assert base64.b64decode(b''.join(rb(D/x['name'])for x in parts))==z
(D/'ARMOR-PARTS.json').write_bytes(dump({'parts':parts,'armor_sha256':H(armor),'archive_sha256':H(z),'archive_bytes':len(z),'combine':'cat evidence.tar.gz.b64.part* | base64 -d > evidence.tar.gz'}))
(D/'ARCHIVE-SHA256SUMS').write_bytes(files['ARCHIVE-SHA256SUMS'])
(D/'ARCHIVE-INFO.json').write_bytes(dump({'archive_sha256':H(z),'archive_bytes':len(z),'members':len(files),'common_roles':13,'final_lane_roles':20,'common_manifest_sha256':H(cm),'crosscompare_sha256':H(rb(D/'CROSSCOMPARE.json')),'native':cross['native']}))
print(json.dumps({'archive':H(z),'bytes':len(z),'members':len(files),'parts':len(parts)},sort_keys=True))
