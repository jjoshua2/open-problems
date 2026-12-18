from targets import *
from evaluator import make,params_for

def package():
 out={}
 for item in list(frozen)+[f'{n}_{r}' for n,r in paths]:
    g,_=dataset(item)
    if isinstance(g,Large):
        p=dict(base=g.p.tolist())
    else:
        p=dict(base=np.r_[g.p,np.zeros(4),g.L*g.r/2].tolist(),angular=reference(g).tolist())
        if 'cext' in g.z:p['ext']=g.z['cext'].tolist()
    f=root/f'controls/{item}.json'
    if not f.exists():continue
    p['variants']=json.load(open(f))
    if isinstance(g,Large):
        models=json.load(open(root/f'checks/shells_{item}.json'))['coeff']
        p['variants'].update({key:models[key] for key in ('joint','scale')})
        slope=root/f'checks/slope_{item}.json'
        if slope.exists():
            v=json.load(open(slope))['coeff']
            p['variants'].update({key:v[key] for key in ('slope','affine')})
    if item in frozen:
        p['variants'].update(frozen[item])
    out[item]=p
 json.dump(out,open(root/'weights.json','w'),separators=(',',':'))
 return out
def verify():
 check={}
 for item,p in package().items():
    g,y=dataset(item)
    fun=make(g.n,g.r)
    x=y[:5,0,7:].copy()
    x[1]=x[0]+np.tile([.113,-.728],g.n)
    x[2]=x[0];x[2,0]+=g.L
    x[3]=x[0];x[3,:4]=x[0,[2,3,0,1]]
    err=grad_err=0.
    for key in p['variants']:
        params=params_for(g.n,g.r,key)
        c=params['coeff']
        z=draw(g,c,2,x=x)
        sign,logs=np.stack([fun(params,g.r*v) for v in x],axis=1)
        assert np.all(sign==z[:,1]) and np.all(sign[:4]==sign[0]*np.array([1,1,1,-1]))
        err=max(err,float(abs(logs-z[:,0]).max()),float(np.ptp(logs[:4])))
        if key in ('all','joint','slope'):
            direction=np.random.default_rng(102).normal(size=x.shape[1])
            direction/=np.linalg.norm(direction)
            eps=1.e-4
            def F(t):return fun(params,g.r*(x[0]+t*direction))[1]
            fd=(8*(F(eps)-F(-eps))-F(2*eps)+F(-2*eps))/(12*eps)
            grad_err=max(grad_err,float(abs(fd-z[0,6:]@direction)))
    print(item,err,grad_err,flush=True)
    assert err<2.e-8 and grad_err<1.e-6
    check[item]=dict(log=err,gradient=grad_err)
 json.dump(check,open(root/'checks/parity.json','w'),indent=1)
if __name__=='__main__':verify()
