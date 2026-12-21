"""Average force Gram matrix per chain. The exact observable definition matters."""
from metrics import *
direction=np.array(json.load(open('shells/data/direction.json'))['slope'])
ids=np.array([i for i in range(26) if i%13 not in (9,12)])
def prepare(tag):
    x,n,r,e,u=bank(tag);K=5e5/n/r**2
    f=[];q=[];c=[]
    for pos in range(0,len(x),96):
        v=x[pos:pos+96]
        a=fields(v)[0][:,:8]
        b=np.concatenate([feat(v,2,w) for w in (old,narrow(2))],1)[:,ids]
        t=b.transpose(0,2,1)@direction[ids]
        z=np.concatenate([a,b,t[:,None]],1)
        g=z[:,:,1:];f.append(z[:,:,0].copy())
        q.append(g@g.transpose(0,2,1));c.append(np.zeros(z.shape[:2]) if u is None else K*(g@u[pos:pos+len(v),:,None])[:,:,0])
    g=np.concatenate(q).reshape(*e.shape,31,31)
    np.savez(cache/('extended'+tag),f=np.vstack(f),c=np.vstack(c),q=g.mean(1),diag=g[:,:,-1,-1],n=n,r=r,e=e)
    print(tag,'ready',flush=True)
if __name__=='__main__':
    for tag in sys.argv[1:]:prepare(tag)
