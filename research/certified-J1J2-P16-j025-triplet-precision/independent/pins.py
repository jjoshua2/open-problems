from pathlib import Path
import hashlib,json
design=Path('../j025_triplet_precision_design');arc=Path('../j025_triplet_precision_author/archive')
def gitsha(p):
 raw=p.read_bytes();return hashlib.sha1(b'blob '+str(len(raw)).encode()+b'\0'+raw).hexdigest()
n=0;checks=[]
for line in (design/'archive-blobs.txt').read_text().splitlines():
 mode,kind,sha,path=line.split(maxsplit=3);assert kind=='blob'
 rel=path.split('certified-J1J2-P16-j025-full-first-triplet/',1)[1]
 f=arc/rel
 if not f.exists():
  if rel=='author/manifest.json':f=design/'author_manifest.json'
  elif rel=='independent/manifest.json':f=design/'independent_manifest.json'
  else:raise RuntimeError(rel)
 assert gitsha(f)==sha,rel;n+=1;checks.append(dict(path=rel,sha=sha))
assert gitsha(Path('alternate.js'))=='9921a7c4bf443abf97423a693b057b8868faab94'
assert gitsha(arc/'author/source.json')=='d6af44077920bd1be191b65eacc8102465d30916'
assert gitsha(arc/'author/trials.json')=='dfffc642328228aa181c959abf501d09b7b50200'
source=json.load(open(arc/'author/source.json'));assert source['model']=='J1J2' and source['n_sites']==16 and source['boundary']=='P' and source['params']=={'J2':.25}
Path('pins.json').write_text(json.dumps(checks,indent=2)+'\n');print('all pinned archived Git bytes',n)
