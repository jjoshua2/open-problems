"""Cache Dirichlet metric on disjoint halves of B samples."""
import sys
sys.path.insert(0,'wave')
from cubic import *
dest=Path('unified/data')
def record(key,obj):
    (dest/(key+'.json')).write_text(json.dumps(obj,indent=1,allow_nan=False)+'\n')
def load(r,start=0):
    k=cache/f'u{r}_{start}'
    f=np.load(str(k)+'f.npy')
    q=np.load(str(k)+'q.npy',mmap_mode='r')
    e=np.load(cache/f'truth14_{r}.npz')['local'][start:start+16]
    return f,q,e.ravel()
def build(r):
    g=init(f'14_{r}')[0]
    y=np.load(cache/f'wave14_{r}.npy')
    for start in [0,16]:
        k=cache/f'u{r}_{start}'
        F=[]
        q=np.lib.format.open_memmap(str(k)+'q.npy',mode='w+',dtype=float,shape=(16384,46,46))
        for j,a in enumerate(chunks(y[start:start+16],1024)):
            z=terms(g,a[:,7:])
            F.append(z[:,:,0].copy())
            q[j*1024:(j+1)*1024]=(z[:,:,1:]@z[:,:,1:].transpose(0,2,1))*(5e5/g.n/g.r**2)
        q.flush()
        np.save(str(k)+'f.npy',np.vstack(F))
        print(k,flush=True)
if __name__=='__main__':
    for r in sys.argv[1:]:build(int(r))
