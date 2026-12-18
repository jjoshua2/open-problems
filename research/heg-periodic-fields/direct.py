from validate import *
def diagnostic(g,c,y):
 x=y[:16,0,7:]
 b=g.draw(x=x);v=g.draw(x=x,trial=c)
 z=features(g,x)
 h=z.transpose(0,2,1)@c[:-1]
 a=np.tanh(h[:,0]+c[-1]);gg=(1-a[:,None]**2)*h[:,1:]
 # Differentiate the independent feature gradients, then take the trace.
 t=1e-5;eye=t*np.eye(x.shape[1]);lap=0.
 for s in [1,-1]:
    w=features(g,x[:3,None]+s*eye).transpose(0,2,1)@c[:-1]
    grad=(1-np.tanh(w[:,:1]+c[-1])**2)*w[:,1:]
    lap+=s*np.trace(grad.reshape(3,len(eye),len(eye)),axis1=1,axis2=2)/(2*t)
 err=[float(np.max(abs(v[:,0]-b[:,0]-a))),float(np.max(abs(v[:,6:]-b[:,6:]-gg))),float(np.max(abs(v[:3,2]-b[:3,2]-lap)))]
 assert max(err)<1e-5,err
 return err
def scan(g,c,x):
 def log(x):
    return np.stack([g.draw(x=x)[:,0],g.draw(x=x,trial=c)[:,0]],axis=1)
 v=log(x);a={}
 for t in [.08,.14,.3,.5,.7,.85]:
    b=2*(log(t*x)-v)+g.n*g.d*np.log(t)
    a[t]=dict(max=b.max(0).tolist(),positive=(b>0).sum(0).tolist(),median=np.median(b,0).tolist(),extra_max=float((b[:,1]-b[:,0]).max()))
 return a
def do(item,full=True):
 g=Gas(*map(int,item.split('_')));c=forecast(g.n,g.r)['primary'] if item in test else source(g.n,g.r)
 y=bank(g,31000)
 ans=dict(err=diagnostic(g,c,y))
 x=np.random.default_rng(8713).uniform(-g.L/2,g.L/2,(64,g.n*g.d))
 ans['random']=scan(g,c,x)
 ans['equilibrium']=scan(g,c,y[:,::64,7:].reshape(-1,g.n*g.d))
 if full:
    t=time.time();a=g.draw(seed=71000,chains=48,count=1024,trial=c)
    e=a[:,:,5].mean(1)
    def stats(v):
        return [float(v.mean()),float(v.std(ddof=1)/len(v)**.5)]
    def diff(v):
        return float((v[::2].mean()-v[1::2].mean())/np.hypot(stats(v[::2])[1],stats(v[1::2])[1]))
    ans.update(seconds=time.time()-t,energy=stats(e),start_z=diff(e),log_start_z=diff(a[:,:,0].mean(1)),rhat=[rhat(a[:,:,i]) for i in [0,5]],accept_min=a[:,-1,6].min(),kinetic_check=stats((a[:,:,2]+2*a[:,:,3]).mean(1)))
    np.save('../banks/'+item+'_direct',a)
 json.dump(ans,open('results/'+item+'_direct.json','w'),indent=1)
 print(item,ans['err'],ans.get('energy'),ans.get('start_z'),ans.get('rhat'),flush=True)
if __name__=='__main__':
 for item in sys.argv[1:] or test+train:do(item)
