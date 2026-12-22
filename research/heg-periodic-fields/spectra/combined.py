"""Compare a reprojected pair + Padé state to directly sampled P25. Freeze center on old training data."""
from pairtest import *
from validate import prepare
def record(id):
    m,p,q=prepare(id,'P25');n=m.n;src,b,bands=kspace(n)
    y=bank('direct'+id)[:8,::2]
    x=y[:,:,7:].reshape(-1,n*2)
    c=np.vstack([src(x[i:i+96],2,n,False)[:,:,0] for i in range(0,len(x),96)]).mean(0)
    z=readout('pair'+id);assert z['bands']==bands
    models={};T=[];offset=[]
    for name in ('all','high','low'):
        t=np.array(z['results'][name]['coeff']);v=-c@t
        models[name]=dict(t=t,offset=v);T.append(t);offset.append(v)
    T.append(np.r_[q[-36:-6],q[-5:-3],np.zeros(b)]);offset.append(q[-6])
    save('models'+id,dict(bands=bands,models=models))
    return src,np.array(T),np.array(offset)
def compare(id,tag,src,T,off):
    y=bank(tag)[:,::3];n=int(id[1:]);x=y[:,:,7:].reshape(-1,n*2);vals=[]
    for i in range(0,len(x),64):
        z=T@src(x[i:i+64],2,n,False);v=z[:,:,0]+off
        F=np.arcsinh(v);D=z[:,:,1:]/np.hypot(1.,v[:,:,None])
        u=F[:,:3]-F[:,3:];kin=5e5/n/900*((D[:,:3]-D[:,3:])**2).sum(2)
        vals.append(np.stack([u,kin],-1))
    a=np.concatenate(vals).reshape(*y.shape[:2],3,2);out={}
    for key,arr in zip(['all','high','low'],a.transpose(2,3,0,1)):
        u,g=arr;W=np.exp(2*u);E=y[:,:,5];diff=leave(E)-leave(W*(E+g))/leave(W)
        out[key]=dict(gain=err(diff),ess=W.mean()**2/np.mean(W**2),peak=W.max()/W.mean(),kinetic=g.mean())
    save('versus'+tag,out)
    print(tag,[(k,np.round(z['gain'],3),round(z['ess'],3)) for k,z in out.items()],flush=True)
if __name__=='__main__':
    for id in sys.argv[1:]:
        name=id[:4] if '114' in id else id[:3]
        compare(name,'P25'+id,*record(name))
