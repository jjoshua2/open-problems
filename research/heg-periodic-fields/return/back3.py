"""Transfer the improved torus metric and smooth limiter back to the 3D cells."""
from targets import *
from combined import shape
def field(g,x,c):
    b=c[:-1].reshape(5,11)[:4,:][:,[0,1,5,6,7]].ravel()
    z=modes(g,x,2,1).transpose(0,2,1)@b
    v=np.tanh(z[:,0]+c[-1])
    z[:,0]=v;z[:,1:]*=(1-v[:,None]**2)
    return z
def spectrum(g,x):
    z=shape(g,x)
    a=json.load(open('spectrum.json'))[str(g.r)]
    v=np.tanh(a['scale']*(z[:,0]-a['center']))
    z[:,0]=v;z[:,1:]*=(1-v[:,None]**2)*a['scale']
    return z
def donor3(r,order):
    def get(i):
        f=root/f'screen/14_{i}.json'
        if f.exists():return np.array(json.load(open(f))[str(order)]['models']['vec'])
        return np.array(json.load(open(root/'data/models.json'))[f'14_{i}'][str(order)]['vec'])
    a,b=(30,60) if r<60 else (60,80)
    return get(a)+(get(b)-get(a))*((r-a)/(b-a))
def run(r):
    g=Gas(14,r)
    y=g.draw(seed=201000,count=1024)
    original=forecast(14,r)['primary'] if r in [40,70,90] else source(14,r)
    p=donor3(r,2);q=donor3(r,6)
    L=[]
    for a in chunks(y,512):
        x=a[:,7:]
        z=field(g,x,original)
        s=spectrum(g,x)
        layers=[np.zeros_like(z),z+s]
        for c,order in [(q,6),(p,2)]:
            u=modes(g,x,order).transpose(0,2,1)@c[:-1]
            v=u[:,0]+c[-1];h=1+(v/1.5)**6
            u[:,0]=v*h**(-1/6);u[:,1:]*=h[:,None]**(-7/6)
            layers.extend([u,u+s])
        layers.append(z)
        u=np.stack(layers,1)
        L.append(np.stack([u[:,:,0],(u[:,:,1:]**2).sum(2)*5e5/g.n/r**2],2))
    d=np.vstack(L).reshape(*y.shape[:2],-1,2)
    a=stats(g,y,d,['base','combined','sixth','sixth_plus','second','second_plus','original'])
    print(r,np.round(a['all_energy'],2),np.round(a['weights_ess'],2),a['gain'][0],a['se'][0],flush=True)
    json.dump(a,open(root/f'checks/back_{r}.json','w'),indent=1)
if __name__=='__main__':
    for r in [40,70,90,30,60,80]:run(r)
