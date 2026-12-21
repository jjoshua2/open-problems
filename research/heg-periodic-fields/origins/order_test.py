"""The same local contrast and disjoint spin-axis test on the crossed 74-electron states."""
from pathlib import Path
import json,sys,numpy as np
sys.path.insert(0,'shells')
from distance import probabilities,calc
sys.path.insert(0,'stiffness')
from analyze import leave,jk,split_z
def measure(name):
    y=np.load('../banks/'+name+'.npy',mmap_mode='r')
    x=y[:,:,7:];n=x.shape[-1]//2;h=x.shape[:2]
    x=x.reshape(-1,n,2)
    g=np.vstack([probabilities(x[i:i+64],verify=(i==0))[0] for i in range(0,len(x),64)]).reshape(*h,2,9)
    a=leave(g.mean(1));A=(a[:,:,1]-a[:,:,2])/a[:,:,0]
    D=(g[:,:,:,1]-g[:,:,:,2]-A[0]*g[:,:,:,0])/a[0,:,0]
    ans=dict(raw=jk((a[:,:,1]/a[:,:,0])@[-1,1]),gap=jk(A@[-1,1]),check=split_z(D@[-1,1]))
    # Disjoint and site statistics, retaining all chains.
    b=np.vstack([calc(x[i:i+48]) for i in range(0,len(x),48)]).reshape(*h,7,5)
    c=leave(b.mean(1))
    for label,i in [('outer',3),('all',5),('site',6)]:
        q=c[:,i]
        ans[label]=dict(hex=jk(q[:,1]/q[:,0]),raw=jk(q[:,3]/q[:,2]),spin=jk(q[:,4]/q[:,2]))
    print(name,'pp',np.round(np.array(ans['gap'])*100,3),'site',np.round(ans['site']['hex'],4),'hex,spin x1e4',np.round(1e4*np.array([ans['outer']['hex'],ans['outer']['spin']]),2).tolist(),flush=True)
    return ans
if __name__=='__main__':
    res={}
    for file in sys.argv[1:]:
        res[file]=measure(file)
        Path('origins/data/order.json').write_text(json.dumps(res,indent=1))
