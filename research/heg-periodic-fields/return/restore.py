from pathlib import Path
import json,hashlib,urllib.request
for name,entry in json.loads(Path('return/muse.json').read_text()).items():
    f=Path(name)
    f.parent.mkdir(exist_ok=True,parents=True)
    data=f.read_bytes() if f.exists() else urllib.request.urlopen(entry['url'],timeout=60).read()
    if hashlib.sha256(data).hexdigest()!=entry['sha256']:
        raise ValueError(f'Input hash mismatch for {name}')
    if not f.exists():f.write_bytes(data)
