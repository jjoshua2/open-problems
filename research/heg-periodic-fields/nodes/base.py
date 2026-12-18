import sys
sys.path.insert(0,'unified')
from spin import *
from shells import sl
dest=Path('nodes/data')
def store(key,a):
    (dest/(key+'.json')).write_text(json.dumps(a,indent=1,allow_nan=False)+'\n')
def getj(g):
    if g.d==3:return spinvec(g.r)
    return np.array(json.load(open(dest/f'base{g.n}_{g.r}.json'))['v'])
def make(item):
    g=Gas(*map(int,item.split('_')))
    y=np.load(cache/f'{item}_31000.npy')[:8]
    F=[];Q=[]
    for a in chunks(y,512):
        x=np.ascontiguousarray(a[:,7:])
        sh=np.zeros((len(x),8,1+2*g.n))
        sl.shells(g.n,g.L,len(x),x.ctypes.data,sh.ctypes.data)
        z=np.concatenate([modes(g,x,6),sh],1)
        F.append(z[:,:,0].copy())
        Q.append((z[:,:,1:]@z[:,:,1:].transpose(0,2,1))*(5e5/g.n/g.r**2))
    v,j=fit((np.vstack(F),np.vstack(Q),y[:,:,5].flatten()))
    store('base'+item,dict(v=v.tolist(),loss=j))
    z=draw(g,v,6,seed=811000+g.r*100,count=1024,thin=4,burn=1100,chains=32)
    np.save(cache/f'nx{item}',z[:,:,7:])
    print(item,se(z[:,:,5]),rh(z[:,:,0]),flush=True)
if __name__=='__main__':
    for item in sys.argv[1:]:make(item)
