import sys
sys.path.insert(0,'order')
from screen import *
from triangle import features
from shell_fit import compute
def evaluate(tag):
    g,v,c,*_=bank('14_30-2')
    item='14_30-2'
    Z=np.load(cache/(tag+'.npz'));x=Z['x'];h=x.shape[:2]
    u=np.array(json.load(open(dest/'quad14_30-2.json'))['results']['charge']['step'][23:27])
    z0=dets(g,x,v,dress)[:,0];z1=detq(g,x,np.r_[v,u])[:,0]
    f=amplitude(g,x,c)
    K=5e5/g.n/g.r**2
    def energy(q):
        return f[:,4]*1.e6/g.n/g.r-K*(f[:,2]+q[:,2]+((f[:,6:]+q[:,3:])**2).sum(1))
    ref=z1 if tag=='qdraw' else z0
    e=energy(z1)
    fit=json.load(open(out/'data'/('triangle'+item+'.json')))['fits']['both']
    vals=[]
    for b in chunks(x,192):
        F=features(g,b)[0].transpose(0,2,1)@fit['w']
        F[:,0]+=fit['offset']
        A=raw(g,b).transpose(0,2,1)@c[:-1];A[:,0]+=c[-1]
        def capped(m):
            a,b=limit(m[:,0],6)
            return np.column_stack([a,b[:,None]*m[:,1:]])
        vals.append(capped(A+F)-capped(A))
    d=np.vstack(vals)
    model=json.load(open(dest/'resp14_30-2.json'))
    w=np.array(model['fit']['orth']['weights'])
    mu=np.array(model['mu'])
    V=compute(g,x).transpose(0,2,1)@w;r=V[:,0]-mu@w
    W=1+2*r+2*r*r
    D=np.column_stack([.5*np.log(W),V[:,1:]*((1+2*r)/W)[:,None]])
    d[:,0]+=z1[:,0]-ref[:,0]
    np.savez(cache/('target'+tag),x=x,e=e.reshape(h),delta=d+D)
    print(tag,h,flush=True)
if __name__=='__main__':
    for tag in sys.argv[1:]:evaluate(tag)
