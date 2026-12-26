"""Build a configuration fixture directly from the saved single-copy translations."""
import numpy as np
from pathlib import Path
from hashlib import sha256
from urllib.request import urlopen
import json
REPO='quantum-many-body-leaderboard/quantum-many-body-leaderboard'
REF='8f93cdc52874c5da118c520485f6ce9b5d2eda16'
ID='Hubbard/rectangular-6x32_192_P_84_8'
SHA='673849f45f1ae0468401cf99afb5808c2e46b4f1bb5d98568115482f53ce06d0'

def instance():
    path=Path('instance32.json')
    if path.exists(): data=path.read_bytes()
    else:
        with urlopen(f'https://raw.githubusercontent.com/{REPO}/{REF}/data/{ID}.json',timeout=60) as r:
            data=r.read()
    if sha256(data).hexdigest()!=SHA or json.loads(data)['instance_id']!=ID:
        raise ValueError('instance changed')
    if not path.exists():
        with path.open('xb') as f:f.write(data)

def reference():
    z=np.load('runs.npz',allow_pickle=False)
    h=np.load('translations.npz',allow_pickle=False)
    # 128 non-neighboring inputs. Logs are taken from the alternate solver path,
    # including the parity of the one-site shift already folded into s.
    x=np.concatenate([z[f'32_{seed}_x_X'][::4,:8].reshape(-1,192) for seed in [735,791]])
    a=np.concatenate([h[f'32_{seed}'][::4,:8,:2].reshape(-1,2,3) for seed in [735,791]])
    m=a[...,0].max(-1)
    v=(a[...,1]*np.exp(a[...,0]-m[:,None])).sum(-1)
    assert np.all(v!=0)
    np.savez('reference.npz',x=np.column_stack([x>>1,x&1]),
             logpsi=m+np.log(abs(v))+1j*np.where(v<0,np.pi,0.0))

if __name__=='__main__':
    instance()
    reference()
