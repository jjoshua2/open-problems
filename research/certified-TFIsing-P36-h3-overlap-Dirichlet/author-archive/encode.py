"""Lossless byte transforms only, no physics calculations or score reconstruction."""
import json,hashlib,pathlib,numpy as np
A=pathlib.Path('../tfi_P36_overlap_author');E=pathlib.Path('encoded');E.mkdir(exist_ok=True)
arrs={
 'residual-min.bin':(8,(262144,),None),
 'residual-arg.bin':(1,(262144,),None),
 'ratio-low.bin':(8,(262144,18),None),
 'ratio-high.bin':(8,(262144,18),'ratio-low.bin'),
 'mismatch.bin':(8,(262144,),None),
 'cost.bin':(8,(262144,),None),
 'A3.bin':(8,(4096,4096),None),
 'A3-choice.bin':(1,(4096,4096),None)}
M=[]
for name,(width,shape,base) in arrs.items():
 p=A/name;a=np.fromfile(p,dtype=f'<u{width}').reshape(shape)
 # Modular byte-identical transforms, never treat data as physical values.
 if base:a=np.subtract(a,np.fromfile(A/base,dtype=f'<u{width}').reshape(shape),dtype=a.dtype)
 # For uint64, reversible modulo-2^64 first differences on each array axis.
 if width==8:
  for axis in range(a.ndim):
   z=np.moveaxis(a,axis,0).copy();z[1:]=np.subtract(z[1:],z[:-1],dtype=a.dtype);a=np.moveaxis(z,0,axis)
 b=np.ascontiguousarray(a).reshape(-1).view(np.uint8).reshape(-1,width).T.copy()
 out=E/name;out.write_bytes(b.tobytes())
 M.append(dict(file=name,width=width,shape=shape,subtract_base=base,difference_axes=list(range(a.ndim)) if width==8 else [],raw_sha=hashlib.sha256(p.read_bytes()).hexdigest(),encoded_sha=hashlib.sha256(out.read_bytes()).hexdigest(),bytes=p.stat().st_size))
 print(name,p.stat().st_size,flush=True)
(E/'encoding.json').write_text(json.dumps(M,indent=2))
