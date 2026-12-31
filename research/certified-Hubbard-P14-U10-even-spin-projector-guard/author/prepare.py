import json,hashlib
from pathlib import Path
from fractions import Fraction as F
import numpy as np
def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
assert sha('parent-diamagnetic-SHA256SUMS')=='e1d4afb83d56dfb0ebac9b794e6b77a967aca1014a8bc867f5d39d9bc2bceb68'
assert sha('parent-winding-SHA256SUMS')=='947b737f0031139780d9fe120c14c26c5a0f2f7d41477862ef9f38303508af81'
src=Path('source.json').read_bytes();assert hashlib.sha1(b'blob '+str(len(src)).encode()+b'\0'+src).hexdigest()=='96bded2281dd3ec6348ffb822007aebc56591a4c'
s=json.loads(src);assert s['instance_id']=='Hubbard/chain_14_P_4_10' and s['params']=={'Nf':4,'U':10} and s['n_sites']==14 and s['boundary']=='P'
mapping=np.load('physical-map.npy');sizes=np.load('sizes.npy');reps=np.load('representatives.npy')
assert len(mapping)==1002001 and len(reps)==71603 and np.array_equal(np.bincount(mapping),sizes)
assert np.count_nonzero(sizes==7)==63 and np.count_nonzero(sizes==14)==71540
q=list(map(int,open('q.txt')));assert len(q)==71603 and min(q)>0 and max(q)==2**50
rows=[tuple(map(int,l.split())) for l in open('moments.tsv')];assert len(rows)==71603
X=[]
for k,(i,u,d,g,a,x) in enumerate(rows):
 assert i==k and tuple(reps[k])==(u,d) and int(sizes[k])==g and q[k]==a
 assert F(x,a)>=F(-30319576,3015223);X.append(x)
assert min(F(x,a) for x,a in zip(X,q))==F(-30319576,3015223)
np.asarray(q,dtype='<i8')[mapping].tofile('q-full.i64');np.asarray(X,dtype='<i8')[mapping].tofile('X-full.i64')
Path('prepare-receipt.json').write_text(json.dumps(dict(parent_q_sha=sha('q.txt'),parent_map_sha=sha('physical-map.npy'),full=1002001,expanded_q_sha=sha('q-full.i64'),expanded_X_sha=sha('X-full.i64')),indent=2)+'\n')
