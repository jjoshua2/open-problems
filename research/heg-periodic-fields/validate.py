from forecast import *
from theory import *
import json,os
def rhat(x):
 z=x.reshape(len(x)*2,-1);m=z.shape[1]
 return float(np.sqrt(1-1/m+np.var(z.mean(1),ddof=1)/np.var(z,axis=1,ddof=1).mean()))
def contrast(x):
 def ratio(a):
    u=a.sum(axis=0)
    return u[:,1]/u[:,0]
 def jk(a):
    v=a.sum(0)-a
    return v[:,:,1]/v[:,:,0]
 def parts(s):
    return np.stack((s[1]-s[2],s[0]-s[2]))
 def err(a):
    return np.std(a,axis=0)*np.sqrt(len(a)-1)
 y=x.sum(1);p=ratio(y);j=jk(y);est=parts(p);se=err(parts(j.T).T)
 a,b=y[::2],y[1::2]
 start=(parts(ratio(a))-parts(ratio(b)))/np.hypot(err(parts(jk(a).T).T),err(parts(jk(b).T).T))
 a,b=x[:,0],x[:,1]
 split=(parts(ratio(a))-parts(ratio(b)))/err(parts((jk(a)-jk(b)).T).T)
 return dict(energy=p.tolist(),energy_se=err(j).tolist(),gain=est.tolist(),se=se.tolist(),start_z=start.tolist(),time_z=split.tolist())
def compression(g,c):
 x=np.random.default_rng(8713).uniform(-g.L/2,g.L/2,(64,g.n*g.d))
 def log(x):
    return g.draw(x=x)[:,0]+np.tanh(features(g,x)[:,:,0]@c[:-1]+c[-1])
 v=log(x)
 return max(float(np.max(2*(log(x*t)-v)+g.n*g.d*np.log(t))) for t in [.08,.14,.3,.5,.7,.85])
def assess(g,y,D):
 w=np.exp(2*D[:,:,:,0])
 e=y[:,:,5,None]+D[:,:,:,1]
 z=np.stack([w,w*e],3)
 z=z.reshape(len(y),2,-1,z.shape[2],2).sum(2)
 ess=w.mean((0,1))**2/(w*w).mean((0,1))
 share=w.sum(1).max(0)/w.sum((0,1))
 ans=dict(rhat=[rhat(y[:,:,i]) for i in [5,0]],accept_min=y[:,-1,6].min(),weights_ess=ess.tolist(),max_chain=share.tolist())
 ans.update(contrast(z[:,:,:3]))
 ans['banks']=[contrast(q[:,:,:3]) for q in np.split(z,2)]
 ans['all_energy']=(z[:,:,:,1].sum((0,1))/z[:,:,:,0].sum((0,1))).tolist()
 ans['controls_vs_primary_se']=[]
 v=z.sum(1);u=v.sum(0)-v;t=u[:,:,1]/u[:,:,0]
 ans['controls_vs_primary_se']=(np.std(t-t[:,2:3],axis=0)*np.sqrt(len(t)-1)).tolist()
 ans['pass']=bool(max(ans['rhat'])<=1.05 and min(ess[:3])>=.15 and max(share[:3])<=.1 and max(abs(np.array(ans['start_z']+ans['time_z'])))<=3.5)
 return ans,z
def compute(g,y,models):
 C=np.stack(list(models.values()),axis=1);ans=[]
 for a in chunks(y):
    z=features(g,a[:,7:])
    t=(z.transpose(0,2,1)@C[:-1]).transpose(0,2,1)
    t[:,:,0]=np.tanh(t[:,:,0]+C[-1])
    t[:,:,1:]*=1-t[:,:,:1]**2
    h=features(g,a[:,7:],True)
    t=np.concatenate([h,t],1)
    ans.append(np.stack([t[:,:,0],np.sum(t[:,:,1:]**2,2)*5e5/g.n/g.r**2],2))
 d=np.concatenate(ans).reshape(*y.shape[:2],-1,2)
 return np.concatenate([np.zeros_like(d[:,:,:1]),d],axis=2)
def validate(item):
 g=Gas(*map(int,item.split('_')));check(g)
 models=forecast(g.n,g.r) if item in test else dict(primary=source(g.n,g.r))
 y=np.concatenate([bank(g,s) for s in (31000,41000)])
 D=compute(g,y,models)
 a,z=assess(g,y,D)
 a['labels']=['base','grok']+list(models)
 a['compression_max']=compression(g,models['primary'])
 a['pass'] &= a['compression_max']<0
 a['file']=g.path
 np.save('../banks/'+item+'_sums',z)
 np.save('../banks/'+item+'_delta',D[:,:,:3])
 json.dump(a,open('results/'+item+'.json','w'),indent=1)
 print(item,a['pass'],np.round(a['gain'],2),np.round(a['se'],2),np.round(a['weights_ess'][:3],2),np.round(a['all_energy'],1),flush=True)
if __name__=='__main__':
 for item in sys.argv[1:] or test+train:
    validate(item)
