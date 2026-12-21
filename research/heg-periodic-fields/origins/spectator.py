"""Contrast the two quadrupoles on exactly the same samples. Train on even chains, test on odd."""
from color import feat,old,a3,jk,leave,cache,dest,np,json
def test(tag,d,r,w):
    y=np.load(cache/(tag+'.npy'),mmap_mode='r')
    n=(y.shape[-1]-7)//d
    E=y[:,:,5];x=y[:,:,7:].reshape(E.size,n*d)
    K=5e5/n/r**2
    X=[];G=[]
    for i in range(0,len(x),128):
        z=feat(x[i:i+128],d,w)[:,[4,5,6,10,11]]
        X.append(z[:,:,0].copy());g=z[:,:,1:]
        G.append(K*(g@g.transpose(0,2,1)))
    X=np.vstack(X).reshape(*E.shape,5);G=np.vstack(G).reshape(*E.shape,5,5)
    X-=X[::2].mean((0,1));b=(X[::2]*(E[::2]-E[::2].mean())[:,:,None]).mean((0,1));M=G[::2].mean((0,1))
    x=X[1::2];q=G[1::2];e=E[1::2]
    def av(z):return leave(z.mean(1))
    def testone(v):
        u=x@v;w=np.exp(2*np.arcsinh(u));c=((q@v)*v).sum(-1)/(1+u*u)
        gain=av(e)-av(w*(e+c))/av(w)
        return dict(t=v.tolist(),gain=jk(gain),ess=w.mean()**2/(w*w).mean(),max_weight=w.max()/w.mean()),gain
    ans={};a={}
    for k,t in dict(signed=[1],pair=[4],both=[1,4],old=[0,1,2,3],all=[0,1,2,3,4]).items():
        v=np.zeros(5);v[t]=-np.linalg.solve(M[t][:,t],b[t]);ans[k],a[k]=testone(v)
    ans['increment']=jk(a['all']-a['old'])
    ans['corr']=M[1,4]/np.sqrt(M[1,1]*M[4,4])
    print(tag,w[1],np.round([ans[z]['gain'] for z in a]+[ans['increment']],3).tolist(),flush=True)
    return ans
if __name__=='__main__':
    data={}
    for t,d,r in [('mixAAA',2,30),('mixBBB',2,30),('confirmpost30',3,30),('restartpost',3,90),('restartsecond',3,90)]:
        data[t]={k:test(t,d,r,w) for k,w in (dict(wide=old) if d==2 else dict(wide=old,tight=(a3,2.4,2.4-a3))).items()}
    (dest/'spectator.json').write_text(json.dumps(data,indent=1))
