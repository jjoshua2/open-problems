"""Proves every stored certificate again and rebuilds the table of floors.

    python3 replay.py            all of them
    python3 replay.py strip      only names that start so
"""
import json
import os
import re
import subprocess
import sys
import certify

names = sorted(f[:-4] for f in os.listdir(os.path.join(certify.HERE, "certificates")) if f.endswith(".npz"))
stored = json.load(open(os.path.join(certify.HERE, "certificates", "floors.json")))
for name in names:
    if name.startswith(sys.argv[1] if len(sys.argv) > 1 else ""):
        kind, size, a, b = re.fullmatch(r"([a-z]+)([0-9x]+)_(\d+)-(\d+)", name).groups()
        bound = certify.replay(kind, size, f"{a}/{b}")
        assert bound >= float(stored[name]) - 1e-8, "weaker than recorded"
if len(sys.argv) == 1:
    subprocess.run([sys.executable, os.path.join(certify.HERE, "corner.py"), "0", "1/5", "3/10", "2/5", "1/2"], check=True)
    subprocess.run([sys.executable, os.path.join(certify.HERE, "table.py")], check=True)
