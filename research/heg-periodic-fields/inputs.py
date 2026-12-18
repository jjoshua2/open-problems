"""Restore the pinned, hash-checked source checkpoints and uniform parity probes."""
from pathlib import Path
import json, hashlib, urllib.request
def restore():
    manifest=json.loads(Path("inputs.json").read_text())
    for name,entry in manifest.items():
        target=Path(name)
        target.parent.mkdir(exist_ok=True,parents=True)
        data=target.read_bytes() if target.exists() else urllib.request.urlopen(entry['url'],timeout=60).read()
        if hashlib.sha256(data).hexdigest()!=entry['sha256']:
            raise ValueError(f"Input hash mismatch for {name}")
        if not target.exists():
            target.write_bytes(data)
    Path("model").mkdir(exist_ok=True)
    Path("results").mkdir(exist_ok=True)
    Path("../banks").mkdir(exist_ok=True)
    import numpy as np
    for name,coef in json.loads(Path("sources.json").read_text()).items():
        np.save("model/"+name,coef)
if __name__=="__main__": restore()
