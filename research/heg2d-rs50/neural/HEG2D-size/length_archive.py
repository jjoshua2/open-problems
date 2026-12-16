# SPDX-License-Identifier: Apache-2.0
"""Coefficient audit only. Includes suspended checkpoints. No energy claims."""
from length_fit import np,Path,folder
from first_edge import evaluate,old
from base import save
import hashlib
def one(path):
    name=path.parent.name.removeprefix('square_').split('_')[:5]
    n,_,up,down,r=name
    n,r,up=int(n),int(r),int(up)
    length=r*np.sqrt(n*np.pi)/2
    a=np.load(path)
    u,c=[],[]
    for key,gamma in [('par',1/3),('anti',1.)][:1 if n==up else 2]:
        f=a['u_'+key]
        b=np.insert(f,1,(3*length**2*f[0]-gamma)/length**3)
        u.append(b*length**np.arange(3,len(b)+3))
        v=a['eta_'+key]
        c.append(v*length**np.arange(3,len(v)+3))
    p=a['p'].copy()
    if up==n and 'ps' in a:p+=a['ps']
    k=float(a['w'][0])*(2*length)**2 if 'w' in a else 0.
    args=n,r,up,np.array(u),np.array(c),k,p
    if len(p)==4:
        for x,y in zip(args,old(path)):np.testing.assert_array_equal(x,y)
    out=evaluate(args)
    out.update(sha256=hashlib.sha256(path.read_bytes()).hexdigest(),n=n,r=r,up=up,k=k)
    return out
def audit():
    results={}
    for d in ['response','mixed','repair','transfer','expansion']:
        path=Path('../HEG2D-'+d)/('states' if d=='transfer' else 'models')
        for p in sorted(path.glob('*/params.npz')):
            if d=='mixed' and p.parent.name.endswith('_15'):continue
            results[str(p)]=one(p)
    return results
if __name__=='__main__':
    s=audit()
    save(folder/'archive.json',s)
    for k,v in s.items():
        print(k.split('/')[-2],np.round(list(v['rms'].values()),5),round(v['offset'],6))
