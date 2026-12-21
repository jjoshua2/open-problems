from common import *
def load(tag):
    with np.load(cache/('triple'+tag+'.npz')) as v:
        e=v['E'];f=v['F'];q=v['Q']
    cross=np.load(cache/('cross'+tag+'.npy')).reshape(*e.shape,50) if tag in ('direct74','star74','compact74') else np.zeros((*e.shape,50))
    return e,f.reshape(*e.shape,50),q.reshape(*e.shape,50,50),cross
def split(a,train=True):
    return [v[:len(v)//2] if train else v[len(v)//2:] for v in a]
def moments(a):
    e,f,q,cross=a;E=e.ravel();F=f.reshape(-1,50);G=q.mean((0,1),dtype=float)
    center=F.mean(0);x=F-center
    return (x.T@(E-E.mean())/len(E)+cross.mean((0,1)),G,center,x.T@x/len(E))
def solve_step(m,index,alpha=.006):
    b,G,c,C=m;t=np.zeros_like(b)
    i=np.array(index);t[i]=fit(G[np.ix_(i,i)],-b[i],alpha);return t
def evaluate(a,t,c,gate=1):
    e,f,q,cross=a;z=(f-c)@t
    k=np.einsum('...j,j->...',q@t,t)
    v=z/np.hypot(1,z)
    if gate==1:u=np.arcsinh(z)+v**3/6;dv=(1+.5*v*v*(1-v*v))/np.hypot(1,z)
    elif gate==0:u=np.arcsinh(z);dv=1/np.hypot(1,z)
    elif gate==-1:u=z;dv=1
    w=np.exp(2*u);h=e+k*dv**2+2*dv*(cross@t)
    change=leave(e)-leave(w*h)/leave(w)
    return dict(gain=err(change),ess=w.mean()**2/np.mean(w*w),peak=w.max()/w.mean(),rms=z.std(),mean=z.mean(),cost=np.mean(w*k*dv**2)/w.mean())
def channels():
    idx=[(i,j) for i in range(4) for j in range(i+1)]
    pairs=list(range(10));charge=[10+k*10+l for k in range(4) for l,(i,j) in enumerate(idx) if i<2]
    return dict(pair=pairs,scalar=list(range(20)),dipole=pairs+list(range(20,30)),quad=pairs+list(range(30,40)),oct=pairs+list(range(40,50)),charge=pairs+charge,full=list(range(50)))
def main(tag):
    a=load(tag);m=moments(split(a));b,G,c,C=m
    table=dict(center=c.tolist())
    for name,i in channels().items():
        t=solve_step(m,i);r=evaluate(split(a,False),t,c)
        r.update(pred=-b@t,step=t.tolist());table[name]=r
    dump('screen'+tag,table)
    print(tag,*[round(table[k]['gain'][0],2) for k in channels()],'+-',round(r['gain'][1],2),'ESS',round(r['ess'],2),'rms',round(r['rms'],2),flush=True)
if __name__=='__main__':
    for tag in sys.argv[1:]:main(tag)
