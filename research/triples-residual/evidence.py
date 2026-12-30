"""Preserve the standard pair records and verifier messages."""
import json,subprocess,sys
from pathlib import Path
paths=[Path("package.log"),Path("entry/pair.log")]
paths+=[Path("entry/pair")/p for p in ("plan.json","logpsi.log","first.log","second.log","first.json","second.json","entry.json","summary.json","combine.log")]
out={p.name:p.read_text() for p in paths if p.is_file()}
Path("evidence.json").write_text(json.dumps(out,indent=2)+"\n")
subprocess.run([sys.executable,"emit.py","evidence.json"],check=True)
