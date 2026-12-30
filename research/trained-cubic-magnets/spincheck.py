"""Pointwise singlet test on the fixed reference centers. No energy fit or sampling."""
from pilot import C,ptr,integer,np,json
from pathlib import Path
import sys,struct
n=int(sys.argv[1])
centers=np.load(f'ref-{n}-1.npz')['x']
assert centers.shape==(48,n)
# Choose one Sz=1 configuration adjacent to each center deterministically.
# For S+|psi> to vanish the signed amplitudes of all its predecessors must sum to zero.
rows=[]
for k,x in enumerate(centers):
    y=x.copy()
    y[np.flatnonzero(x<0)[k%(n//2)]]=1
    for site in np.flatnonzero(y>0):
        z=y.copy()
        z[site]=-1
        rows.append(z)
rows=np.ascontiguousarray(rows,np.int8)
assert np.all(rows.sum(1)==0)
record=json.loads(Path(f'result{n}.json').read_text())
Path('control.dat').write_bytes(Path(f'{n}state.dat').read_bytes()+
                 struct.pack('<i32d',3,*record['pc'],*record['parent']))
so=C.CDLL('./fast.so')
so.qmbl_init.argtypes=[C.c_char_p]
so.logpsi.restype=None
so.logpsi.argtypes=[ptr,integer,integer,ptr,ptr]
for arm in (0,1,2,3):
    name=f'host-{n}-{arm}.dat' if arm else 'control.dat'
    assert so.qmbl_init(name.encode())==0
    re=np.empty(len(rows)); im=np.empty(len(rows))
    so.logpsi(rows.ctypes.data,len(rows),n,re.ctypes.data,im.ctypes.data)
    re=re.reshape(48,-1)
    signs=np.where(im.reshape(re.shape)==0,1.,-1.)
    u=np.exp(re-re.max(axis=1,keepdims=True))*signs
    relative=abs(u.sum(1))/abs(u).sum(1)
    assert np.isfinite(relative).all()
    print('SPINCHECK',json.dumps(dict(n=n,arm=arm,witnesses=len(relative),
          max=float(relative.max()),median=float(np.median(relative)),
          count_above_1e_7=int((relative>1e-7).sum()),worst=int(relative.argmax()))),flush=True)
