"""Reconstruct the public checkpoints from the pinned state and frozen run."""
from pathlib import Path
import hashlib,json,sys,struct,base64
n,arm=map(int,sys.argv[1:3])
result=json.loads(Path(f'result{n}.json').read_bytes())
parent=Path(f'{n}state.dat').read_bytes()
w=result['models'][str(arm)]['weights']
assert len(w)==27 and w[3]==0
packed=parent+struct.pack('<i32d',arm,*result['pc'],*w)
print('CHECKPOINT',n,arm,len(packed),hashlib.sha256(packed).hexdigest())
for offset in range(0,len(packed),2400):
    print('PARAMETER',offset,base64.b64encode(packed[offset:offset+2400]).decode())
