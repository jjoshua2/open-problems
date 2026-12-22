"""Finite cell spin structure factors and their complex twist contrasts."""
from base import *
from twists import L,product,jv
from scipy.optimize import minimize_scalar
from scipy.integrate import quad
libf=ct.CDLL('./spectra/fourier.so');libf.spinwaves.argtypes=[I,I,I,I,V,V,V];libf.spinwaves.restype=None
B=2*np.pi*np.linalg.inv(L.T)
grid=np.array(list(product(range(-34,35),repeat=2)))
g=np.ascontiguousarray([a for a in grid if tuple(a)>(0,0) and np.linalg.norm(a@B)<9],dtype=np.int32)
k=g@B;q=np.linalg.norm(k,axis=1)
def W(x,R=3.6):return 48*R**4*jv(6,R*x)/(R*x)**4/(1.8**2*.75**3)
def weights(R=3.6):return -2/120*W(q,R)*np.exp(2j*(np.angle(k[:,0]+1j*k[:,1])+np.pi/6))
bins=[0,1,1.5,2,2.5,3,3.6,4.2,9]
mask=np.array([(q>=i)&(q<j) for i,j in zip(bins,bins[1:])])
def free(t):
    ix=np.argsort(np.linalg.norm((grid+.5*np.array(t))@B,axis=1))
    occ=set(map(tuple,grid[ix[:60]]))
    return np.array([1-sum((i+h,j+l) in occ for i,j in occ)/60 for h,l in g])
def structure(y):
    x=y[:,:,7:].reshape(-1,120,2)
    a=np.ascontiguousarray(x@B.T);z=np.empty((len(x),len(g)));lim=int(abs(g).max())
    assert lim<=40
    libf.spinwaves(len(x),120,len(g),lim,g.ctypes.data,a.ctypes.data,z.ctypes.data)
    test=abs((np.r_[np.ones(60),-np.ones(60)]@np.exp(1j*x[0]@k.T)))**2/120
    assert abs(test-z[0]).max()<1.e-10
    return z.reshape(*y.shape[:2],-1)
def parts(z):return np.stack([np.real(z),np.imag(z)],-1)
def summary(z):
    a=parts(z)
    return np.stack([a.mean(0),a.std(0,ddof=1)/np.sqrt(len(a))],-1)
def run(key):
    a=readout(key);t=a['twist'];s0=free(t);z=structure(bank(key))
    S=z.mean(1);v=weights();pred=(s0-1)@v
    assert max(abs(parts(pred)-a['free']))<1.e-10
    means=np.array([a[h]['value'][0] for h in ['spinRe','spinIm']])
    actual=(S-1)@v
    assert abs(parts(actual.mean())-means).max()<2.e-5
    ratio=S@mask.T/(mask@s0)
    out=dict(free=parts(pred),truncationError=parts(actual.mean())-means,measured=summary(actual),
             waves=summary((S-1)@(mask*v).T),freeWaves=parts((mask*v)@(s0-1)),ratio=summary(ratio)[:,0],
             q1=q.min(),ratioFirst=summary(S[:,q.argmin()]/s0[q.argmin()])[0])
    save('waves'+key,out);np.save(cache/('waves'+key),S)
    print(key,'ratios',ratio.mean(0).round(2),'error',out['truncationError'],flush=True)
def analyze(keys,tag_out='contrast'):
    states={}
    for key in keys:
        t=readout(key)['twist'];s=free(t);S=np.load(cache/('waves'+key+'.npy'))
        tag=''.join(map(str,t));states[tag]=[s,S]
    out=dict(bins=bins,peak=minimize_scalar(lambda x:-W(x),bounds=(.1,2.5),method='bounded').x)
    out['peakW']=W(out['peak'])
    out['quadError']=max(abs(W(v)-quad(lambda r:r**3/1.8**2*((1-r*r/3.6**2)/.75)**3*jv(2,v*r),0,3.6)[0]) for v in [.5,1.,1.46,2.,3.81])
    for label in ('11','01'):
        sa,A=states[label];sb,H=states['10']
        # The two sets are independent. Pair equally indexed chains for the difference.
        z=A-H;ds=sa-sb;v=weights();F=(mask*v)@ds;obs=z@(mask*v).T
        sh=(A+H)@mask.T/(mask@(sa+sb));pred=sh@F
        ans=dict(free=parts(F),actual=summary(obs),totalFree=parts(F.sum()),total=summary(obs.sum(1)),
                 radialPrediction=summary(pred),excess=summary(obs.sum(1)-pred),radii={})
        for R in [2.8,3.2,3.6,4.,4.4]:
            u=weights(R);f=ds@u;real=z@u
            ans['radii'][str(R)]=dict(free=parts(f),actual=summary(real),ratio=summary(real/f))
        ans['above3']=summary(obs[:,5:].sum(1));ans['below3']=summary(obs[:,:5].sum(1))
        ans['band1to25']=summary(obs[:,1:4].sum(1));ans['bandFree']=parts(F[1:4].sum())
        out[label]=ans
    save(tag_out,out)
    print('peak',out['peak'],out['peakW'],flush=True)
    for l in ('11','01'):print(l,[(k,np.round(out[l][k],5)) for k in ('totalFree','total','above3','radialPrediction','excess')],flush=True)
if __name__=='__main__':
    keys=['sp3210_145100000','sp3211_145101000','sp3201_145102000']
    for key in keys:run(key)
    analyze(keys)
