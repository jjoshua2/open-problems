"""Replay the four cohorts without access to the original codebase."""
import numpy as np
import json,hashlib
from pathlib import Path
import subprocess,sys
for line in Path('SHA256SUMS').read_text().splitlines():
    sha,name=line.split('  ',1)
    assert hashlib.sha256(Path(name).read_bytes()).hexdigest()==sha,name
files=['valid.json','test.json','direct.json','mixed.json']
original={p:json.loads(Path(p).read_text()) for p in files}
# Use a temporary directory so the archive stays intact.
import tempfile,shutil
with tempfile.TemporaryDirectory() as tmp:
    root=Path(tmp)
    for n in ['cache','direct']:
        (root/n).symlink_to(Path(n).resolve(),target_is_directory=True)
    for script,args in [('replay_triads.py',['valid']),('replay_triads.py',['test','local']),('summarize_direct.py',[]),('summarize_mixed.py',[])]:
        subprocess.run([sys.executable,str(Path(script).resolve()),*args],cwd=root,check=True,stdout=subprocess.DEVNULL)
    def compare(a,b):
        if isinstance(a,dict):
            assert a.keys()==b.keys()
            for k in a:compare(a[k],b[k])
        else:np.testing.assert_allclose(a,b,rtol=1e-9,atol=1e-8)
    for file in files:
        compare(original[file],json.loads((root/file).read_text()))
        print('PASS',file)
