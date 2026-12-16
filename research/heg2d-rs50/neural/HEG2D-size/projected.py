# SPDX-License-Identifier: Apache-2.0
"""Predeclared contrasts, exact one-parameter minima and influence tests."""
from metric import *
import predict25 as ft, mode_bank as mb, shell_law, size_eval, shortlaw, liquid
from audit import diag
from scipy.optimize import minimize_scalar
converted=['29','29s','29x','37','37s','37x','blind']
controls=['42','42x','37pol']
same=['18','18new','21','26','26new','58']
allrows=converted+controls+same+list(ft.tests)

def vectors(name):
    # Initialize both normalizations even if their coefficients coincide.
    k=cases[name][1]
    normal=basepoint(name)
    other=normal.copy()
    if name not in same:other[2]=1-normal[2]
    delta=norm_change(name)*(normal[2]-other[2])
    return k,normal,other,delta

def forecast(name):
    k,normal,other,delta=vectors(name)
    if name in ft.tests:return ft.forecast(k,*ft.trial(k)[1:])
    _,p,_=(crossed.load if name in crossed.cases else check_action.load)(name)
    if normal[2]:p['p']+=delta
    return ft.forecast(k,p,delta)

def minimum(a,b):
    # Empirical energy of fixed widened core. Derive offset, slope, curvature once.
    c=b.copy();c[0]=1
    z=evaluate(a,c)
    gram=a[:,:,2+2*D:]
    g=a[:,:,2+D+1]+2*gram[:,:,1]+2*c[2]*gram[:,:,6]
    K=gram[:,:,5]
    def energy(l):
        w=weights(z[:,:,0]+l*a[:,:,3])
        return np.sum(w*(z[:,:,1]+l*g+l*l*K))
    v=minimize_scalar(energy,bounds=(-1.,1.),method='bounded',options={'xatol':1.e-7})
    assert v.success
    return v.x
def optimal(a,b,c):
    def result(x):
        t,u=minimum(x,b),minimum(x,c)
        return np.array([t,u,t-u])
    val=result(a)
    jk=np.stack([result(np.delete(a,i,0)) for i in range(len(a))])
    err=np.std(jk,axis=0,ddof=1)*(len(a)-1)/np.sqrt(len(a))
    # Check against direct evaluation and a global mesh for further minima.
    for v,m in [(b,val[0]),(c,val[1])]:
        def func(z):
            e=arm(a,v,z)
            return (weights(e[:,:,0])*e[:,:,1]).sum()
        assert func(m)<=min(map(func,np.linspace(-1,1,41)))+1.e-7
        np.testing.assert_allclose(m,opt(a,v)[0],atol=.0001)
    return dict(zip(['normal','doubled','shift'],np.stack([val,err],axis=1),strict=True))
def valid(d):return bool(d['rhat']<=1.05 and max(d['split_z'])<=3)
def describe(v):
    d=diag([v],{0:1})
    m=stats(v)
    d.update(ess=m[3],peak=m[5],ok=bool(valid(d) and m[3]>=.15 and m[5]<=.25))
    return d
def params(name,lam,best):
    k,b,c,_=vectors(name)
    h=np.eye(D)[1];w=np.eye(D)[0]
    d={'zero':np.zeros(D),'normal':b,'doubled':c,
       'third':b+w+h/3,'shell':b+w+h*lam,
       'normal_min':b+w+h*best['normal'][0],'doubled_min':c+w+h*best['doubled'][0]}
    for j,v in [('normal',b),('doubled',c)]:
        d[j+'_W']=v+w
        d[j+'_H']=v+h/3
        d[j+'_WH']=v+w+h/3
    return d
def process(name):
    k,b,c,delta=vectors(name)
    f=forecast(name)
    a=read(name)
    best=optimal(a,b,c)
    vec=params(name,f['shift'],best)
    z={j:evaluate(a,v) for j,v in vec.items()}
    arms={j:describe(v) for j,v in z.items()}
    def diff(labels,coeff):
        d=diag([z[j] for j in labels],dict(enumerate(coeff)))
        d['ok']=bool(valid(d) and all(arms[j]['ok'] for j in labels))
        return d
    d=dict(predicted=f,optimum=best,arms=arms)
    d['optimum_ok']=bool(arms['normal_min']['ok'] and arms['doubled_min']['ok'] and
                        all(abs(best[j][0])<.999 for j in ['normal','doubled']))
    d['gain']=diff(['third','shell'],[1,-1])
    d['gain_vs_reciprocal_quarter']=diff(['normal','shell'],[1,-1])
    d['regret']=diff(['shell','normal_min'],[1,-1])
    for j in ['W','H','WH']:
        d[j]=diff(['normal','normal_'+j,'doubled','doubled_'+j],[1,-1,-1,1])
    weights0=weights(z['normal'][:,:,0])
    d['kinetic']=[np.sum(weights0*s) for s in [a[:,:,17],-2*(b[2]-c[2])*a[:,:,14],-2*(b[2]-c[2])*a[:,:,18]/3]]
    if name in ft.tests:
        raw=np.load(Path(ft.folder,k+'_arms.npz'))['z']
        d['direct']=size_eval.measure(k,raw,ft.folder,ft.file(k))
        d['direct'].pop('forecast_z')
        d['gain_vs_base']=plasma.record(z['shell'],raw[0])
    print(name,'min,shift',np.round([best['normal'],best['shift']],3).ravel(),'pass',d['optimum_ok'],
          'forecast',round(float(f['shift']),3),'gain',np.round(d['gain']['value'],3),d['gain']['ok'],
          'mix',np.round(d['WH']['value'],3),d['WH']['ok'],'pred',round(float(f['interaction']),3),flush=True)
    return d
def alternatives(name):
    k,_,_,delta=vectors(name)
    return dict(pair=shortlaw.local(k,delta),triplet=shortlaw.triplet(k,delta),
                liquid=liquid.predict(name),conditional=liquid.conditional(*liquid.model(name),delta))
if __name__=='__main__':
    keys=allrows if len(sys.argv)==1 else sys.argv[1:]
    Path('projected').mkdir(exist_ok=True)
    for name in keys:
        save('projected/'+name+'.json',process(name))
    if len(sys.argv)==1:
        save('closures.json',{name:alternatives(name) for name in converted+controls})
