import json,hashlib,base64,gzip
from pathlib import Path
import numpy as np
p=Path('qmbl_pyrochlore_generic_frozen')
w=json.loads((p/'pyroG321_integer.json').read_text())
a=(p.parent/'qmbl_pyrochlore_generic_candidate/local_new_cache.json').read_bytes()
b=(p.parent/'qmbl_exact_mps_charge_frozen/pyroF_warm.json').read_bytes()
assert a==b and hashlib.sha256(a).hexdigest()=='16b5fa82283424bb606563d9fa445ca7539a189f8de36206f216af1debc95289'
c=json.loads(a);G=np.array(c['G'],dtype=object);H=np.array(c['H'],dtype=object);pp=np.array(c['pp'])
keys=w['keys'];assert keys==c['keys']
sign=np.array([-1 if t=='Z' else 1 for k,t,r in keys],dtype=object)
charges=np.array([1 if t=='P' else -1 if t=='M' else 0 for k,t,r in keys])
assert np.array_equal(pp[pp],np.arange(len(keys))) and np.all(sign[pp]==sign) and np.all(charges[pp]==-charges)
for O in (G,H):
 assert np.array_equal(O,O.T) and np.array_equal(O[np.ix_(pp,pp)]*sign[:,None]*sign[None,:],O)
 assert not np.any(O[charges[:,None]!=charges[None,:]])
P={(i,t):np.array(M,dtype=object) for i,t,M in c['P']}
for (i,t),O in P.items():
 d={'Z':0,'P':1,'M':-1}[t]
 assert not np.any(O[(charges[:,None]-charges[None,:])!=d])
 t2={'Z':'Z','P':'M','M':'P'}[t]
 assert np.array_equal(O[np.ix_(pp,pp)]*sign[:,None]*sign[None,:],P[i,t2]*(-1 if t=='Z' else 1))
q=w['q'];assert q[0]==q[-1]==[0] and len(q)==25 and len(w['tensors'])==24
nz=0
for i,t in enumerate(w['tensors']):
 raw=gzip.decompress(base64.b64decode(t['data'],validate=True));assert hashlib.sha256(raw).hexdigest()==t['sha256']
 x=np.frombuffer(raw,dtype='<i4').reshape(t['shape']);assert x.shape==(len(q[i]),len(keys),len(q[i+1]))
 mask=np.array(q[i])[:,None,None]+charges[None,:,None]==np.array(q[i+1])[None,None,:]
 assert not np.any(x[~mask]);nz+=np.count_nonzero(x)
print('exact local matrices byte-identical, Hermitian metrics, operator charge and flip covariance; 24 frozen tensor charges and SHA PASS; nonzeros',nz)
