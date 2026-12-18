"""Additional 3D spectral layer. Each scale uses 12 earlier direct training chains."""
from wavelength import *
def coeff(g):
    m=json.load(open('spectrum.json'))[str(g.r)]
    q=np.sqrt(np.arange(1,37))*2*np.pi/g.L
    z=q*q/4
    t=np.pi*26*50**2/(2*5382.305237705831)*(g.r/50)**1.5
    w=-(1+g.r/20)*t/g.r*3/g.n/q**2*erfc(2*np.sqrt(t)*q/g.r)*np.exp(-z)*z*(1-2*z/7)
    return np.r_[m['scale'],m['center'],w*(q<=6)]
def run(r):
    g=Gas(14,r);s=coeff(g);item=f'14_{r}'
    c=source(14,r) if item in train else forecast(14,r)['primary']
    y=g.draw(seed=106000,count=1536,trial=c)
    x=y[:16,0,7:]
    a=g.draw(x=x,trial=c);b=g.draw(x=x,trial=c,spec=s)
    h=shape(g,x);u=np.tanh(s[0]*(h[:,0]-s[1]))
    err=[np.max(abs(b[:,0]-a[:,0]-u)),np.max(abs(b[:,6:]-a[:,6:]-(1-u[:,None]**2)*s[0]*h[:,1:]))]
    eye=np.eye(42)*1e-5;lap=0.
    for sign in [1,-1]:
        d=shape(g,x[0]+sign*eye);v=np.tanh(s[0]*(d[:,0]-s[1]))
        lap+=sign*np.trace((1-v[:,None]**2)*s[0]*d[:,1:])/2e-5
    err.append(abs(b[0,2]-a[0,2]-lap))
    assert max(err)<1.e-5
    d=shape(g,y[:,:,7:]);z=np.tanh(s[0]*(d[:,0]-s[1]))
    q=(d[:,1:]**2).sum(1)*5e5/g.n/r**2*(s[0]*(1-z*z))**2
    arm=np.stack([z,q],1).reshape(*y.shape[:2],1,2)
    ans,_=assess(g,y,np.concatenate([0*arm,0*arm,arm],2))
    ans['labels']=['field','field','combined']
    ans['err']=err
    a=g.draw(seed=107000,count=1536,trial=c,spec=s)
    e=a[:,:,5].mean(1)
    ans['direct']=[e.mean(),e.std(ddof=1)/np.sqrt(len(e))]
    ans['direct_rhat']=[rhat(a[:,:,j]) for j in [0,5]]
    ans['start_direct']=(e[::2].mean()-e[1::2].mean())/np.sqrt((e[::2].var(ddof=1)+e[1::2].var(ddof=1))/16)
    ans['accept_min_direct']=a[:,-1,6].min()
    for name,probe in [('random',np.random.default_rng(8713).uniform(-g.L/2,g.L/2,(64,42))),('equilibrium',a[:,::48,7:].reshape(-1,42))]:
        v=g.draw(x=probe,trial=c,spec=s)[:,0]
        ans[name]={t:float((2*(g.draw(x=t*probe,trial=c,spec=s)[:,0]-v)+42*np.log(t)).max()) for t in [.08,.14,.3,.5,.7,.85]}
    ans['pass'] &= max(ans['random'].values())<0
    json.dump(ans,open('results/combined'+str(r)+'.json','w'),indent=1)
    print(r,ans['gain'][0],ans['se'][0],ans['energy'][2],ans['direct'],ans['direct_rhat'],ans['start_direct'],flush=True)
if __name__=='__main__':
    for r in [70,90,80,60,40,30]:run(r)
