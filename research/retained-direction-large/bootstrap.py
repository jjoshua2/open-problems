"""Materialize only the pinned source and checkpoints, validating the Git object IDs."""
import hashlib
import json
import sys
import subprocess
from urllib.request import urlopen
from pathlib import Path

def digest(buf):
    return hashlib.sha1(b'blob '+str(len(buf)).encode()+b'\0'+buf).hexdigest()

def main():
    manifest=json.loads(Path('inputs.json').read_text())
    for target,item in manifest.items():
        path=Path(target)
        spec=item['ref']+':'+item['path']
        if path.exists():
            buf=path.read_bytes()
        elif len(sys.argv)>1:
            buf=subprocess.check_output(['git','-C',sys.argv[1],'show',spec])
        else:
            with urlopen('https://raw.githubusercontent.com/jjoshua2/open-problems/'+item['ref']+'/'+item['path'],timeout=60) as f:
                buf=f.read()
        if digest(buf)!=item['sha']:
            raise ValueError(f'wrong blob for {target} at {spec}')
        if not path.exists():
            path.parent.mkdir(parents=True,exist_ok=True)
            path.write_bytes(buf)
    print('Verified',len(manifest),'source and checkpoint blobs')
if __name__=='__main__':
    main()
