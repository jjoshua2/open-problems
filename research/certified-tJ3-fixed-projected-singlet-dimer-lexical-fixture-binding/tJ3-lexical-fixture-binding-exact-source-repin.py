from pathlib import Path
import hashlib,ast,difflib,json
p=Path('/tmp')
def sha(b): return hashlib.sha256(b).hexdigest()
def read(f,h):
 b=(p/f).read_bytes();assert sha(b)==h,(f,sha(b));return b
prefix='tJ3-lexical-fixture-binding'
old='tJ3-fixed-dimer'
oldc=p/'tJ3-fixed-dimer-common-source-20270102';newc=p/f'{prefix}-common-source-20270102'
m=(p/f'{prefix}-common-source-20270102-manifest.sha256').read_bytes()
assert sha(m)=='81e845b72009a4e050f7ff3bb7bd919ad0837caf5569b8e3c4bcfa7fecd1f9d5'
assert len(list(newc.iterdir()))==36
res=[]
for line in m.decode().splitlines():
 h,n=line.split('  ',1);assert sha((newc/n).read_bytes())==h
 if n not in ['CLAIM.md','POSTCLAIM-AUDIT.json','CURRENT-UPPER.md']:assert (newc/n).read_bytes()==(oldc/n).read_bytes()
q={
'27e10b37eabc8870c5ba494bb21b0742e36dbf6f':'bbd61f44370457aeaa894982764bfc8ddd777683',
'72de8650db415662e5460e8f6748571b46cbb1ea':'df6a8225471163478fb578e142f0fc3253b0fecd',
'ac4c78f683b5ba10ecc9119ca7c2131f8172001e80bfcde6e9c633e9d12413c4':sha((newc/'CLAIM.md').read_bytes()),
'86130aebcad232729cc9be520f3019f009c10d1454cfd52f1c456657c3a93efc':sha((newc/'POSTCLAIM-AUDIT.json').read_bytes()),
'a958176567cb61d052860d1d3c3e43ca352d4424740346afc88ceec121189270':sha(m),
'2b7124619778a37979f660c1ab8b1e1ed533c766':'76b3998ccd9fbc0ef2047f4248ac71b87e62a751',
'43498ec02b5ad91c02436917c0affc008f8e9ec675d4bf0ba4b98cf970e149c4':sha((newc/'CURRENT-UPPER.md').read_bytes()),
'tJ3-fixed-projected-singlet-dimer-first-upper':'tJ3-fixed-projected-singlet-dimer-lexical-fixture-binding-first-upper',
old:prefix
}
assert q['ac4c78f683b5ba10ecc9119ca7c2131f8172001e80bfcde6e9c633e9d12413c4']=='0b050f0d9784b645bcd4060d60b6a953f8ca8f991188328b23a770f54d929436'
assert q['86130aebcad232729cc9be520f3019f009c10d1454cfd52f1c456657c3a93efc']=='b5a4289dbd2db9eee193169840aec52ec30316ef370b801fbd345f365852c956'
def emit(src,b,tag,rep,counts):
 out=b
 for x,y in rep.items():
  assert out.count(x.encode())==counts[x],(tag,x,out.count(x.encode()),counts[x])
  out=out.replace(x.encode(),y.encode())
 ast.parse(out)
 dest=p/f'{prefix}-{tag}-hard-disabled-v1.py'
 assert not dest.exists();dest.write_bytes(out)
 diff=p/f'{prefix}-{tag}-authority-repin.diff'
 diff.write_text(''.join(difflib.unified_diff(b.decode().splitlines(True),out.decode().splitlines(True),fromfile=src,tofile=dest.name)))
 res.append(dict(role=tag,source=src,source_sha=sha(b),output=dest.name,sha=sha(out),diff_sha=sha(diff.read_bytes()),counts=counts))
 return out
def activate_preview(b):
 a=b.splitlines(keepends=True);assert a[-1].startswith(b' raise RuntimeError(');return b''.join(a[:-1])+b' sys.exit(main())\n'
a0='tJ3-fixed-dimer-LaneA-checker-hard-disabled-v2-lexical-fixture-only-2027-01-02.py';b0='tJ3-fixed-dimer-LaneB-checker-hard-disabled-v1-2027-01-02.py'
ca=dict(zip(q,[1,1,2,2,1,1,1,1,1]))
a=emit(a0,read(a0,'a440cca1d77d7811abe88b02ca6bec78d30baf4209aa60dcbdda2b11b1b5cfc7'),'LaneA-checker',q,ca)
b=emit(b0,read(b0,'047ca70b006011445d5677079f3b9b2e9dfd915b9363fb69d50c85fa29e3633b'),'LaneB-checker',q,ca)
qr=dict(q)
qr.update({'ee1a8511eb8075ae0ee061b94f1f08f09a01651216b91b1d99dbb4b984808681':sha(a),'ee73143e38fa1fefbab4786eae65b1a632a61f90c50d5603e85dc6956a84795c':sha(activate_preview(a)),'047ca70b006011445d5677079f3b9b2e9dfd915b9363fb69d50c85fa29e3633b':sha(b),'7b3706a318122ca8845df5b25973463e21d5bb52aefc6f2f308a300c48b50e65':sha(activate_preview(b))})
root0='tJ3-fixed-dimer-root-controller-hard-disabled-v1-2027-01-02.py'
r=emit(root0,read(root0,'692d4596b82a320a4b139bb682a573060202186d6a5bfd5538ea135238395e08'),'root-controller',qr,dict(zip(qr,[1,1,1,1,1,1,0,1,6,1,1,1,1])))
# Parent remains truly inert, root hash placeholder intentionally not populated until independent static+sole activation approval.
par0='tJ3-fixed-dimer-direct-parent-hard-disabled-v1-2027-01-02.py'
pp=emit(par0,read(par0,'e784b12e21e37f0615f6beef2da8e1d7ee55d8b5c43e074856daac96878b30cc'),'direct-parent',{old:prefix},{old:5})
report={'distinct_scope':q['tJ3-fixed-projected-singlet-dimer-first-upper'],'manifest':sha(m),'a_preview_activation_sha':sha(activate_preview(a)),'b_preview_activation_sha':sha(activate_preview(b)),'root_preview_activation_sha':sha(r.replace(b'ENABLED=False',b'ENABLED=True',1)),'sources':res,'no_code_execution':True}
(p/f'{prefix}-source-repin-report.json').write_text(json.dumps(report,sort_keys=True,indent=2)+'\n')
print(json.dumps(report,indent=2))
