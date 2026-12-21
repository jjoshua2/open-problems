from pathlib import Path
import sys, numpy as np
sys.path.insert(0,'shells')
from exterior import probabilities
cache=Path('../banks')
def load(tag):
    if tag=='fresh26':return np.load(cache/'fresh26.npz')['x']
    return np.load(cache/(tag+'.npy'),mmap_mode='r')[:,:,7:]
def compute(tag):
    x=load(tag);n=x.shape[2]//2
    a=x.reshape(-1,n,2)
    rows=np.vstack([probabilities(a[start:start+64],start==0)[0] for start in range(0,len(a),64)])
    np.save(cache/('ring'+tag),rows)
    print(tag,'ring',len(rows),flush=True)
if __name__=='__main__':
    for tag in sys.argv[1:]:compute(tag)
