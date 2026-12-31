from pathlib import Path
import hashlib,json
d=Path('../j05_singlet_precision_design');a=Path('../j05_singlet_precision_author/archive')
def gitsha(p):
 raw=p.read_bytes();return hashlib.sha1(b'blob '+str(len(raw)).encode()+b'\0'+raw).hexdigest()
checks=[]
for line in (d/'archive-blobs.txt').read_text().splitlines():
 mode,kind,sha,path=line.split(maxsplit=3);assert kind=='blob'
 rel=path.split('certified-J1J2-P16-j05-full-first-excitation/',1)[1]
 f=a/rel if rel.startswith('independent/') else a/'author'/rel
 if not f.exists():
  if rel=='manifest.json':f=d/'manifest.json'
  elif rel=='independent/manifest.json':f=d/'independent_manifest.json'
  else:raise RuntimeError(rel)
 assert gitsha(f)==sha,rel;checks.append(dict(path=rel,sha=sha))
assert len(checks)==61 and gitsha(Path('alternate.js'))=='5b27e6cf5799400e6a59b67759c58bc4522e5bd5'
s=json.load(open(a/'author/source.json'));assert s['model']=='J1J2' and s['n_sites']==16 and s['boundary']=='P' and s['params']=={'J2':.5}
Path('pins.json').write_text(json.dumps(checks,indent=2)+'\n');print('all pinned archived Git bytes',len(checks))
