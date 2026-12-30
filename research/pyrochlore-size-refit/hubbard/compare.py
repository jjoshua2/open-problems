"""Train on one seed. Report both raw and Hermitian paired differences."""
import sys,json
import numpy as np
from pathlib import Path
sys.path.insert(0,'..')
from fit import solve

def data(seed):
    data=np.load(f'diag8-{seed}.npz')
    info=json.loads(str(data['info']))
    x=np.column_stack([np.ones(len(data['el'])),data['f']])
    y=np.column_stack([data['el'],data['h']])
    return info,x,y

def train():
    meta,x,y=data(46125)
    a=np.eye(11)[0]
    co={'frozen':a*.987901654179859+np.eye(11)[1]*.001717528353889462}
    paths={}
    for k,c,old,b in [('single',[1],True,0.),('retain',range(1,11),True,0.),
                      ('reset',range(1,11),False,0.),('variance',range(1,11),True,.05)]:
        t,paths[k]=solve(x,y,a,c,ridge=.5,beta=b,steps=3,recycle=old)
        co[k]=.5*(a+t)
    np.testing.assert_allclose(paths['reset']['trace'][0],paths['retain']['trace'][0])
    json.dump(dict(coefficients={k:v.tolist() for k,v in co.items()},fits=paths,train=meta),
              open('fit25.json','x'),indent=1)
    print('single slope',co['single'][1])

def totals(seed,co):
    info,x,y=data(seed)
    e=y[:,0,None]
    d=x@co-1
    hd=y@co-e
    # Include all samples. Use <psi|H delta> = <H psi|delta> for the
    # paired estimate only. Raw local-energy estimates and weights retained.
    w=(1+d)**2
    raw=(1+d)*(e+hd)
    adj=e+2*d*e+d*hd
    ep=np.broadcast_to(e,d.shape)
    a=np.stack([ep,w,raw,adj,(e+hd)**2],axis=-1).reshape(info['chains'],info['count'],len(co.T),5)
    base=e.mean()
    influence=(adj-ep)-(w-1)*base
    diagnostics=[]
    for j in range(w.shape[1]):
        v=influence[:,j]
        b=np.sort(abs(v-v.mean()))[::-1]
        k=int(len(v)**.5)
        diagnostics.append(dict(ess=w[:,j].mean()**2/np.mean(w[:,j]**2),hill=1./np.log(b[:k]/b[k]).mean(),
                            max_share=b[0]**2/(b@b)))
    return info,a.reshape(len(a),2,-1,*a.shape[2:]).mean(2),diagnostics

def evaluate(z,names):
    a=z.mean(1)
    def val(a):
        b,w,raw,adj,h2=a.T
        return np.stack([b,raw/w,raw/w-b,adj/w-b,h2/w-(raw/w)**2])/64
    v=val(a.mean(0))
    leave=np.array([val(t) for t in (a.sum(0)-a)/(len(a)-1)])
    def stat(i,k,j=None):
        s=v[k,i]
        r=leave[:,k,i].copy()
        if j is not None:
            s-=v[k,j]
            r-=leave[:,k,j]
        return dict(value=s,se=r.std()*(len(a)-1)**.5,min_delete=r.min(),max_delete=r.max())
    ans={name:{key:stat(i,k) for k,key in enumerate(['parent','raw_energy','raw_shift','paired','variance'])}
         for i,name in enumerate(names)}
    ans['history_delta']=stat(names.index('retain'),3,names.index('reset'))
    return ans
if __name__=='__main__':
    if sys.argv[1]=='fit':train()
    else:
        co=json.load(open('fit25.json'))['coefficients']
        names=list(co)
        stages=[totals(seed,np.column_stack(list(co.values()))) for seed in (46225,46325)]
        allstats=np.stack([a[1] for a in stages])
        out=dict(names=names,stages=[dict(meta=m,result=evaluate(a,names),influence=d) for m,a,d in stages],
                 combined=evaluate(np.concatenate(allstats),names))
        np.savez_compressed('chains25.npz',names=names,stats=allstats)
        json.dump(out,open('result25.json','w'),indent=1)
        for name in names:
            print(name,*[round(r[name]['paired']['value']*1e6,3) for r in [s['result'] for s in out['stages']]],out['combined'][name]['paired'])
