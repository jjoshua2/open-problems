from forecast128 import *
from start import bank
def measure():
    prior=json.load(open('lowq/data/forecast128.json'))
    out={};D=[];W=basis(q,v)
    for j in [0,1]:
        y=bank('tri128_'+str(j))
        x=y[:,:,7:].reshape(-1,N,2);z=np.ascontiguousarray(x@B.T)
        S=np.empty((len(z),len(g)))
        assert abs(g).max()<=40
        sp.libf.spinwaves(len(z),N,len(g),int(abs(g).max()),g.ctypes.data,z.ctypes.data,S.ctypes.data)
        ref=np.abs(np.r_[np.ones(N//2),-np.ones(N//2)]@np.exp(1j*x[0]@(g@B).T))**2/N
        assert abs(S[0]-ref).max()<1.e-10
        y0=((S-1)@W).reshape(*y.shape[:2],-1);D.append(y0)
        out['twist'+str(j)]=dict(means=sp.summary(y0.mean(1)),peak=max(S.mean(0)))
        np.save(sp.cache/('waves128_'+str(j)),S.reshape(*y.shape[:2],-1).mean(1))
    Z=D[1]-D[0];Z=np.concatenate([Z[:,:,:5].sum(2,keepdims=True),Z[:,:,5:].sum(2,keepdims=True),Z],2)
    h=Z.mean(1);d,e=np.split(Z,2,axis=1);s=sp.summary(h);start=sp.summary(h[::2]-h[1::2]);drift=sp.summary((d-e).mean(1))
    out.update(labels=['low','high']+sp.bins[:-1],observed=s,start=start,time=drift,
               residual=sp.parts(h[:,:2].mean(0))-prior['total'])
    print('observed, res, startZ, driftZ',s[:2],out['residual'],(start[:,:,0]/start[:,:,1])[:2],(drift[:,:,0]/drift[:,:,1])[:2],flush=True)
    Path('lowq/data/observed128.json').write_text(json.dumps(out,indent=1,default=lambda v:v.tolist())+'\n')
if __name__=='__main__':measure()
