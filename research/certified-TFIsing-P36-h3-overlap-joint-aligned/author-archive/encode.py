"""Lossless byte-difference storage against immutable previous actual banks; no physics evaluation."""
import hashlib,json,pathlib,numpy as np
A=pathlib.Path('../tfi_P36_overlap_joint_author');P=pathlib.Path('../tfi_P36_overlap_author');E=pathlib.Path('patches')
M=[]
for name,w in [('cost.bin',8),('A3.bin',8),('A3-choice.bin',1)]:
 p=A/name;b=P/name;old=np.fromfile(b,dtype=f'<u{w}');new=np.fromfile(p,dtype=f'<u{w}')
 assert old.shape==new.shape and len(old)<2**32
 idx=np.flatnonzero(old!=new).astype('<u4');val=new[idx]
 (E/(name+'.index')).write_bytes(idx.tobytes());(E/(name+'.values')).write_bytes(val.tobytes())
 M.append(dict(file=name,width=w,count=len(old),changed=len(idx),old_sha=hashlib.sha256(b.read_bytes()).hexdigest(),new_sha=hashlib.sha256(p.read_bytes()).hexdigest(),index_sha=hashlib.sha256((E/(name+'.index')).read_bytes()).hexdigest(),values_sha=hashlib.sha256((E/(name+'.values')).read_bytes()).hexdigest()))
 print(name,'total',len(old),'changed',len(idx))
(E/'mapping.json').write_text(json.dumps(M,indent=2))
