#!/usr/bin/env python3
"""Deterministic archive of immutable already-produced proof artifacts. No candidate or auditor invoked."""
from pathlib import Path as P
import base64,gzip,hashlib,io,json,stat,tarfile
T=P('/tmp');tag='eCEPP28-B256-distinct-production';O=T/(tag+'-publication-20270102')
C=T/(tag+'-common-source-20270102');A=T/(tag+'-LaneA-actual-20270102');B=T/(tag+'-LaneB-actual-20270102')
R=T/(tag+'-root-native-20270102');D=T/(tag+'-parent-direct-20270102');X=T/(tag+'-source-activation-20270102')
H=lambda b:hashlib.sha256(b).hexdigest()
G=lambda b:hashlib.sha1(('blob '+str(len(b))+'\0').encode()+b).hexdigest()
def read(p):
 a=p.lstat();assert stat.S_ISREG(a.st_mode) and a.st_nlink==1
 b=p.read_bytes();z=p.lstat();assert (a.st_dev,a.st_ino,a.st_size,a.st_mtime_ns)==(z.st_dev,z.st_ino,z.st_size,z.st_mtime_ns) and len(b)==a.st_size
 return b
def put(p,b):
 with p.open('xb') as f:f.write(b)
 assert p.read_bytes()==b
def can(x):return (json.dumps(x,sort_keys=True,separators=(',',':'),ensure_ascii=True,allow_nan=False)+'\n').encode()
def manifest(x):return ''.join(H(x[k])+'  '+k+'\n' for k in sorted(x)).encode('ascii')
def tree(p):return {q.relative_to(p).as_posix():read(q) for q in sorted(p.rglob('*')) if not q.is_dir()}
files={}
def add(n,b):
 assert n not in files and not n.startswith('/') and '..' not in n.split('/');files[n]=b
def addtree(name,src):
 for k,v in tree(src).items():add(name+'/'+k,v)
common=tree(C);assert len(common)==129
for k,v in common.items():add('common/'+k,v)
m=read(T/(tag+'-common-source-20270102-manifest.sha256'));assert H(m)=='d4ca99f9c18143d45875bd993354a56bdd74abd78ce9a9c6cbb49a84b50240bc' and m==manifest(common)
add('COMMON.sha256',m)
for l,p in [('A',A),('B',B)]:
 full=tree(p);assert len(full)==178 and all(full[k]==v for k,v in common.items())
 for k,v in full.items():
  if k not in common:add('Lane'+l+'/'+k,v)
 add('FULL-STAGE-'+l+'.sha256',manifest(full))
 final=full['TARGET-FINAL.sha256'];assert len(final.splitlines())==177 and final==manifest({k:v for k,v in full.items() if k!='TARGET-FINAL.sha256'})
 assert full==common|{k:v for k,v in full.items() if k not in common}
for src,name in [(R,'root-native'),(D,'parent-direct'),(X,'source-activation')]:addtree(name,src)
for fn in (
 'root-controller-active-v1.py','root-controller-hard-disabled-v1.py','root-controller-hard-disabled-v2.py',
 'direct-parent-active-v1.py','direct-parent-hard-disabled-v1.py','direct-parent-hard-disabled-v2.py',
 'root-controller-v1-v2-narrow.diff','direct-parent-v1-v2-narrow.diff',
 'root-parent-source-contract-v2-narrow-2027-01-02.md','root-parent-v2-independent-narrow-static-review-2027-01-02.md',
 'root-parent-v2-physical-activation-independent-review-2027-01-02.md',
 'LaneA-source-contract-v1-2027-01-02.md','LaneA-source-contract-v2-narrow-2027-01-02.md',
 'LaneA-v1-v2-exact.diff','LaneA-checker-hard-disabled-v1.py','LaneA-source-v1.diff',
 'LaneB-source-contract-v1-2027-01-02.md','LaneB-v1-contract-readback-addendum-2027-01-02.md','LaneB-v1-exact.diff',
 'capacity-binding-v2-2027-01-02.md','recovery-prospective-2027-01-02.md'):
 add('source-records/'+fn,read(T/(tag+'-'+fn)))
for fn in ('eCEPP28-B256-B-independent-generic-audit.py','eCEPP28-B256-B-independent-generic-audit.log','eCEPP28-B256-independent-cross-registry-audit.py','eCEPP28-B256-independent-cross-registry-audit.log','eCEPP28-B256-independent-cross-registry-review-2027-01-02.md'):
 add('independent/'+fn,read(T/fn))
for fn in ('A-GENERIC-independent-audit.py','A-TARGET-independent-audit-v3.py','B-TARGET-independent-audit.py','B-TARGET-independent-audit.log','B-TARGET-independent-review-original.md','PRODUCTION-DECODER-SOURCE-CONTRACT-v2.md','PRODUCTION-DECODER-INDEPENDENT-REVIEW.md','CAPACITY-v2-independent-prospective-review.md','ROOT-PARENT-SOURCE-CONTRACT-v1.md','PROSPECTIVE-INDEPENDENT-REVIEW.md','COMPARE.py','COMPARE.log','CROSSCOMPARE.json','ROWS.csv','ARCHIVE.py'):
 add('publication/'+fn,read(O/fn))
for q in sorted(O.glob('A-*-independent-audit*.log')):add('publication/'+q.name,read(q))
candidate=read(T/'eCEPP28-B256-upper-registry-publication.md');prior=common['CURRENT-UPPER.md'];assert candidate.startswith(prior) and G(candidate)=='a06a8b88053383503966f9c2dd5d1d34dc202ded'
add('registry-append.md',candidate[len(prior):])
add('README.txt',b'''Exact archived proof and custody for c4a68da41e1a165c27abb99c7cc58e571b4cb6ec. No producer checker rerun.
Common129 is stored once. Reconstruct each full original stage by copying common/* into a fresh directory and overlaying LaneA/* or LaneB/*, without modifying bytes. Verify FULL-STAGE-A.sha256 or FULL-STAGE-B.sha256 from reconstructed directory; 178 original files including TARGET-FINAL.sha256, whose own 177-member manifest remains original. COMMON.sha256 verifies original common129. root-native/, parent-direct/, source-activation/ are complete original trees. Original live directory prefixes were /tmp/eCEPP28-B256-distinct-production- with LaneA-actual-20270102, LaneB-actual-20270102, common-source-20270102, root-native-20270102, parent-direct-20270102, source-activation-20270102. Source records preserve actual activated/disabled root and parent and reviewed source deltas. The root and lane checker source in this archive is evidence, not authority to run or activate it. Independent actual review notes and exact audit sources are included; original stored B generic and B target stdout logs are included. A generic and target reviewer confirmed original stdout was inline-only, no separate log artifact; generic complete stdout retained in its final review, target note explicitly describes diagnostic print error despite actual integer assertion PASS. No fabricated or reconstructed log. Registry candidate is exact original common/CURRENT-UPPER.md plus registry-append.md, Git a06a8b88053383503966f9c2dd5d1d34dc202ded, SHA ea967bfc3d740505c7e1eb6ca731f0af7212d59354de2bb212fb0cde9ab40c9e. publication/CROSSCOMPARE.json and ROWS.csv contain exact common certified endpoints; B CPP is operator-order upper only, not a trial interval. SHA256SUMS lists every other archive member, no directories/symlinks. Tar uses lexicographic names, uid/gid/mtime 0 and mode0644; gzip mtime0/name empty.
''')
add('SHA256SUMS',manifest(files))
buf=io.BytesIO()
with tarfile.open(fileobj=buf,mode='w',format=tarfile.GNU_FORMAT) as tar:
 for n,b in sorted(files.items()):
  ti=tarfile.TarInfo(n);ti.size=len(b);ti.mode=0o644;ti.uid=ti.gid=ti.mtime=0;tar.addfile(ti,io.BytesIO(b))
raw=buf.getvalue();g=io.BytesIO()
with gzip.GzipFile(filename='',fileobj=g,mode='wb',compresslevel=9,mtime=0) as z:z.write(raw)
compressed=g.getvalue()
with tarfile.open(fileobj=io.BytesIO(compressed),mode='r:gz') as t:
 assert all(q.isfile()for q in t.getmembers()) and t.getnames()==sorted(files) and all(t.extractfile(n).read()==b for n,b in files.items())
put(O/'evidence.tar.gz',compressed)
armor=base64.b64encode(compressed);armor=b'\n'.join(armor[i:i+76]for i in range(0,len(armor),76))+b'\n';assert base64.b64decode(armor)==compressed
put(O/'evidence.tar.gz.b64',armor)
put(O/'ARCHIVE-SHA256SUMS',files['SHA256SUMS'])
meta=dict(status='PASS',members=len(files),common_members=129,stage_members_each=178,archive_bytes=len(compressed),archive_sha256=H(compressed),armor_bytes=len(armor),armor_sha256=H(armor),armor_git=G(armor),manifest_sha256=H(files['SHA256SUMS']),uncompressed_tar_sha256=H(raw),raw_payload_bytes=sum(map(len,files.values())),full_stage_A_sha=H(files['FULL-STAGE-A.sha256']),full_stage_B_sha=H(files['FULL-STAGE-B.sha256']))
put(O/'ARCHIVE-INFO.json',can(meta));print(json.dumps(meta,sort_keys=True))
