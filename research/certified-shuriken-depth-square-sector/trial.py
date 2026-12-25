import numpy as np, scipy.sparse as sp
from scipy.sparse.linalg import eigsh
from itertools import combinations
from fractions import Fraction as F
import json,sys,base64,zlib,hashlib
from pathlib import Path
from geom import adj
S=[tuple(p)for p in json.load(open('tile_candidates.json'))[0]['S']]
N=12;assert len(S)==N and len({(x%8,y%4)for x,y in S})==N
edges=[(i,j)for i,j in combinations(range(N),2)if adj(S[i],S[j])]
states=np.array(sorted(sum(1<<i for i in c)for c in combinations(range(N),N//2)),dtype=np.int32);ix=np.full(1<<N,-1,np.int32);ix[states]=np.arange(len(states))
if '--compute'in sys.argv:
 H=sp.csr_matrix((len(states),len(states)),dtype=float);diag=np.zeros(len(states),np.int16)
 for i,j in edges:
  f=((states>>i)^(states>>j))&1;sel=np.flatnonzero(f);dest=ix[states^(f*((1<<i)|(1<<j)))];diag+=1-2*f.astype(np.int16)
  H+=sp.csr_matrix((np.full(len(sel),2.),(dest[sel],sel)),shape=H.shape)
 H+=sp.diags(diag.astype(float))
 ev,V=eigsh(H,k=1,which='SA',tol=1e-12);v=V[:,0];flip=ix[((1<<N)-1)^states];sgn=1 if v@v[flip]>=0 else -1
 v+=sgn*v[flip];v/=max(abs(v));q=np.rint(30000*v).astype('<i2');assert np.array_equal(q,sgn*q[flip])
 raw=q[:len(q)//2].tobytes();d=dict(S=S,sgn=sgn,half=base64.b64encode(zlib.compress(raw,9)).decode(),decoded_half_sha256=hashlib.sha256(raw).hexdigest());Path('trial12.json').write_text(json.dumps(d,indent=2)+'\n')
d=json.load(open('trial12.json'));assert [tuple(p)for p in d['S']]==S
raw=zlib.decompress(base64.b64decode(d['half']));assert hashlib.sha256(raw).hexdigest()==d['decoded_half_sha256']
v=np.frombuffer(raw,dtype='<i2').astype(np.int64);v=np.concatenate([v,d['sgn']*v[::-1]]);assert len(v)==len(states) and max(abs(v))<=30000
norm=sum(int(x)**2 for x in v);hv=0
for i,j in edges:
 f=((states>>i)^(states>>j))&1;dst=ix[states^(f*((1<<i)|(1<<j)))]
 hv+=sum(int(w)*((1-2*int(b))*int(w)+2*int(b)*int(v[q]))for w,b,q in zip(v,f,dst))
assert np.array_equal(v[ix[((1<<N)-1)^states]],d['sgn']*v)
out=dict(S=S,edges=edges,norm=norm,Hraw=hv,site=str(F(hv,4*N*norm)))
Path('trial_rows.json').write_text(json.dumps(out,indent=2)+'\n');print(float(F(out['site'])),out)
