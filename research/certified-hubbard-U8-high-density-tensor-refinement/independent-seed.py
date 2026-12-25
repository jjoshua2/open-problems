from itertools import combinations
import numpy as np,json,hashlib,tarfile,io
from pathlib import Path
t=tarfile.open('qmbl_Hubbard_U8_high_tensor_verified.tar.gz');root=t.getmembers()[0].name
read=lambda n:t.extractfile(root+'/'+n).read()
for line in read('SHA256SUMS').decode().splitlines():
 digest,file=line.split(None,1);assert hashlib.sha256(read(file.removeprefix('./'))).hexdigest()==digest
m=json.loads(read('seed_manifest.json'));c=np.load(io.BytesIO(read('q_seed_8_3_4_5_4.npz')),allow_pickle=False)
def maps(k,rx,ry):
 masks=[s for s in range(4096)if s.bit_count()==k];idx={s:i for i,s in enumerate(masks)}
 dest=[];sig=[]
 for s in masks:
  b=[(2-i//4 if rx else i//4)*4+(3-i%4 if ry else i%4)for i in range(12)if s>>i&1]
  dest.append(idx[sum(1<<i for i in b)])
  sig.append((-1)**sum(i>j for a,i in enumerate(b)for j in b[a+1:]))
 return np.array(dest),np.array(sig)
N5,N4=792,495;n=N5*N4;can=np.arange(n);sign=np.ones(n,np.int64)
for rx,ry in [(1,0),(0,1),(1,1)]:
 A,a=maps(5,rx,ry);B,b=maps(4,rx,ry)
 d=(A[:,None]*N4+B[None,:]).ravel();sg=(a[:,None]*b[None,:]).ravel()*int(c['phases'][0])**rx*int(c['phases'][1])**ry
 sel=d<can;can[sel]=d[sel];sign[sel]=sg[sel]
rep=np.unique(can);q=c['reps'][np.searchsorted(rep,can)]*sign;q[c['res_idx']]=c['res'];q=q.astype('<i2')
assert hashlib.sha256(q.tobytes()).hexdigest()==m['sha256']
assert np.array_equal(q,np.load('qmbl_U8_boundary_gate/q_8_3_4_5_4.npy',allow_pickle=False))
assert np.array_equal(q.reshape(N5,N4).T.ravel(),np.load('qmbl_U8_boundary_gate/q_8_3_4_4_5.npy',allow_pickle=False))
for name in ['tensor_8_54_45_relax_second_all_krylov.json','tensor_8_54_45_relax_second_all_krylov.certified.json','registry_rows.json','sources.json']:
 assert read(name)==(Path('qmbl_U8_boundary_gate')/name).read_bytes()
print('PASS archive all SHA256SUMS and independent exact seed reconstruction',len(q),len(rep),m['sha256'])
