"""Restore only previously registered exact bytes, then verify original manifests.
Usage: python restore_prior_duplicates.py /path/to/extracted-g140712 /path/to/extracted-g151987
Run after extracting this bundle in its own directory. Earlier archives must be
extracted exactly as published (concatenate split parts, tar xzf).
"""
from pathlib import Path
import hashlib,json,sys,shutil
root=Path(__file__).resolve().parent
old={'140712':Path(sys.argv[1]).resolve(),'151987':Path(sys.argv[2]).resolve()}
def digest(p):return hashlib.sha256(p.read_bytes()).hexdigest()
for m in json.loads((root/'prior_duplicate_map.json').read_text()):
 p=(root/m['path']).resolve(); r=old[m['source']]; src=(r/m['prior_path']).resolve()
 assert p.is_relative_to(root) and src.is_relative_to(r)
 assert digest(src)==m['sha256']
 p.parent.mkdir(parents=True,exist_ok=True)
 if p.exists():assert digest(p)==m['sha256']
 else:shutil.copyfile(src,p)
 assert digest(p)==m['sha256']
print('Restored all exact prior bytes.')
