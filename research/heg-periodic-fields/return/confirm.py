from reverse import *
from train import compact
from validate import contrast
frozen=json.load(open(root/'frozen.json'))
def old(g,c,y):
    coef=np.array(c[:-1]).reshape(5,11)[:4][:,[0,1,5,6,7]].flatten()
    out=[]
    for a in chunks(y,256):
        z=modes(g,a[:,7:],2,1).transpose(0,2,1)@coef
        u=np.tanh(z[:,0]+c[-1])
        out.append(np.stack([u,(1-u*u)**2*(z[:,1:]**2).sum(1)*5e5/g.n/g.r**2],axis=1))
    return np.vstack(out).reshape(*y.shape[:2],1,2)
def stats(g,y,d,labels):
    a,z=assess(g,y,d)
    a['labels']=labels
    a['by_trial']={}
    for name in labels[2:]:
        i=labels.index(name)
        b={}
        for j,key in enumerate(labels):
            if j==i:continue
            v=contrast(z[:,:,[0,j,i]])
            b[key]={k:v[k][0] for k in ('gain','se','start_z','time_z')}
        a['by_trial'][name]=b
    a['sampling_primary']=a.pop('pass')
    return a
def scan(g,x,models):
    def log(x):
        z=arrays(g,x)[:,:,0]
        c=np.array(list(models.values())).T
        f=z@c[:-1]+c[-1]
        v=g.draw(x=x)[:,0]
        return v[:,None]+np.column_stack([np.zeros(len(v)),z[:,-1],f/(1+(f/1.5)**6)**(1/6)])
    v=log(x);out={}
    for t in [.08,.14,.3,.5,.7,.85]:
        w=2*(log(x*t)-v)+g.n*g.d*np.log(t)
        out[t]=dict(max=w.max(0).tolist(),pos=(w>0).sum(0).tolist(),new=((w>0)&(w[:,:1]<=0)).sum(0).tolist(),median=np.median(w,0).tolist())
    return out
def run(item,idx):
    g=Gas(*map(int,item.split('_')))
    y=g.draw(seed=161000,count=1024)
    np.save('../banks/'+item+'_fresh',y)
    m=frozen[item]
    d=measure(g,y,m)
    names=['base','grok']+list(m)+['field']
    c=forecast(g.n,g.r)['primary'] if item in test else source(g.n,g.r)
    d=np.concatenate([np.zeros_like(d[:,:,:1]),d,old(g,c,y)],2)
    refit=json.load(open('refit.json'))
    if item in refit:
        d=np.concatenate([d,old(g,refit[item],y)],2)
        names+=['refit']
    a=stats(g,y,d,names)
    a['uniform']=scan(g,np.random.default_rng(8713).uniform(-g.L/2,g.L/2,(64,2*g.n)),m)
    a['equilibrium']=scan(g,y[:,::64,7:].reshape(-1,2*g.n),m)
    b=a['by_trial']['pairs3d']['pairs']
    a['sampling_primary'] &= bool(a['weights_ess'][3]>=.15 and a['max_chain'][3]<=.1 and max(abs(b['start_z']),abs(b['time_z']))<=3.5)
    a['pass']=a['sampling_primary'] and max(q['max'][2] for q in a['uniform'].values())<0
    np.save('../banks/'+item+'_new_d',d)
    json.dump(a,open(root/f'checks/{item}.json','w'),indent=1)
    print(item,a['sampling_primary'],a['pass'],np.round([b['gain'],b['se'],a['gain'][0],a['se'][0],a['by_trial']['all']['grok']['gain'],a['by_trial']['all']['field']['gain'],a['weights_ess'][2]],3),flush=True)
if __name__=='__main__':
    for i,item in enumerate(sys.argv[1:] or frozen):run(item,i)
