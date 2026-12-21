from nodal import *
import state54
def repeats(y):
    d=(np.diff(y[:,:,0],axis=1)==0)
    longest=0
    for row in d:
        idx=np.r_[-1,np.flatnonzero(~row),len(row)]
        longest=max(longest,int(np.diff(idx).max()))
    return dict(maxRun=longest,neighborRepeat=d.mean())
def test(r,stage,other,seed):
    p=state54.weights(r,stage);q=state54.weights(r,other);n=54
    h=(20,896);z=np.empty((*h,7+3*n))
    step=.18*(30/r)**.24*(14/n)**.10
    alt=ct.CDLL('./origins/check3.so');alt.sample.argtypes=lib.sample.argtypes;alt.sample.restype=None
    alt.sample(3,n,n//2,r,p.ctypes.data,seed,h[0],2800,h[1],6,step,None,z.ctypes.data,None,None)
    res=dict(seed=seed,state=stage,other=other,draw=stats(z),repeat=repeats(z),paired=compare(p,q,n,r,z))
    print(r,stage,res,flush=True)
    np.save(cache/('confirm'+stage+str(r)),z)
    return res
if __name__=='__main__':
    data=dict(oldPost=repeats(np.load(cache/'post54_90.npy')))
    for i,(r,s,t) in enumerate([(90,'post','second'),(90,'second','post'),(30,'post','node')]):
        data[s+str(r)]=test(r,s,t,28200000+i*100)
        (dest/'confirm.json').write_text(json.dumps(data,indent=1))
