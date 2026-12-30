"""Copy public solver reports into small log records for independent retrieval."""
import base64
import json
from pathlib import Path

for name in ["report.json", "chains.json", "stress.json", "native.json", "extreme.npz"]:
    p = Path(name)
    if not p.exists():
        continue
    s = (base64.b64encode(p.read_bytes()).decode() if p.suffix == ".npz" else
         json.dumps(json.loads(p.read_text()),separators=(",",":"),allow_nan=False))
    for i in range(0,len(s),1800):
        print(f"EVIDENCE|{name}|{i}|{len(s)}|{s[i:i+1800]}")
