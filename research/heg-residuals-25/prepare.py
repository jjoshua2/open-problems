"""Restore the public, immutable inputs to this experiment from Git or GitHub."""
from pathlib import Path
import json
import hashlib
import sys
import subprocess
from urllib.request import urlopen

source = json.loads(Path("inputs.json").read_text())
if "--density" in sys.argv:
    source.extend(json.loads(Path("followup/density-inputs.json").read_text()))
for item in source:
    p = Path(item["path"])
    if "commit" not in item and "--screens" not in sys.argv:
        continue
    if p.is_file():
        data = p.read_bytes()
    elif "commit" not in item:
        with urlopen(item["url"], timeout=60) as response:
            data = response.read()
    else:
        rev, name = item["commit"], item["source"]
        cat = subprocess.run(["git","show",rev+":"+name],capture_output=True)
        if cat.returncode == 0:
            data = cat.stdout
        else:
            url = f"https://raw.githubusercontent.com/jjoshua2/open-problems/{rev}/{name}"
            with urlopen(url,timeout=60) as response:
                data = response.read()
    if hashlib.sha256(data).hexdigest() != item["sha256"]:
        raise ValueError(f"{p} has changed. Preserve the historical run separately.")
    p.parent.mkdir(parents=True,exist_ok=True)
    if not p.exists():
        p.write_bytes(data)
    print(p, item["sha256"])
