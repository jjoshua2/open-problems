# SPDX-License-Identifier: Apache-2.0
"""Evaluate the precommitted spin trials without changing any old registration."""
import spin_lock as sl
from spin_lock import cells,labels,folder,file,read,box,np,save,mb,ws,wf,dp,Path
import size_eval, corner_change as cc, projected as pj
from audit import diag
import sys
def key(name):return 'testSpin_'+name
def activate():
    p=sl.params()
    plan=read('spin_forecasts')
    wf.keys={key(n):k for n,k in cells.items()}
    wf.folder=str(folder)
    for j,k in wf.keys.items():mb.cases[j]=(str(folder),k)
    def trial(k):
        n=labels[list(cells.values()).index(k)]
        return sl.instance(n),p,-np.array(plan[n]['correction'])
    wf.trial=trial
    mb.norm_change=lambda j:-trial(mb.cases[j][1])[2]

def bank(name):
    k=cells[name]
    size_eval.run(k,str(folder),file(name))
    mb.make(key(name))
    if name!='equal':cc.make(key(name))
    cc.slopes(key(name))
    print('bank ready',name,flush=True)

def profiles():
    return dict(normal=np.zeros(5),third=[1.,1/3,0.,0.,0.],neutral=[1.,0.,0.,.25,0.],
                flat=[1.,0.,0.,.25,-1/48],imposed=[0.,0.,1.,0.,0.])

def checks(name):
    import wave_check as wc
    import size_checks,opposite_checks
    k=cells[name]
    j=key(name)
    orig=wc.ws.vecs,wc.ws.scalar,wc.read
    try:
        wc.ws.vecs=lambda j,b:profiles()
        wc.ws.scalar=lambda j:('flat',0)
        wc.read=lambda file:dict(best=dict(doubled=[0])) if file=='wave_results/'+j else orig[2](file)
        out=dict(profile=wc.screen(j),adapter=wc.verify(j))
    finally:wc.ws.vecs,wc.ws.scalar,wc.read=orig
    out['base']=size_checks.checks(k,file(name),str(folder),dict(primary=np.load(file(name))['p']))
    if name!='equal':out['imposed']=opposite_checks.opposite(j)
    save(folder/(name+'_validation.json'),out)

def assess(name):
    k=cells[name]
    j=key(name)
    mb.check(j)
    raw=np.load(folder/(k+'_arms.npz'))['z']
    direct=size_eval.measure(k,raw,str(folder),file(name))
    direct.pop('forecast_z')
    g=mb.read(j)
    z={tag:mb.evaluate(g,np.array(v)) for tag,v in profiles().items()}
    z['base']=raw[0]
    arms={t:pj.describe(v) for t,v in z.items()}
    gains={a:ws.pair(z[a],z['flat'],arms,a,'flat') for a in ['base','normal','third','neutral']}
    def moment(a):
        sub=[dp.projection(np.delete(a,i,axis=0)) for i in range(24)]
        return {tag:np.column_stack([v,np.std([s[tag] for s in sub],axis=0,ddof=1)*23/np.sqrt(24)])
                for tag,v in dp.projection(a).items() if tag in ('alpha','cost','slope')}
    t=np.load(cc.folder/(j+'_slope.npz'))
    tangent=moment(t['z'])
    a=raw[1:5]
    np.testing.assert_allclose(tangent['cost'][:,0],[direct[x][0] for x in dp.labels],atol=1e-7,rtol=0)
    def contrast(x,m):
        results={label:diag(x,{i:int(t) for i,t in enumerate(row) if t}) for label,row in zip(dp.labels,m)}
        tests=[pj.describe(v) for v in x]
        return dict(results=results,arms=tests,ok=bool(all(v['ok'] for v in tests) and all(pj.valid(v) for v in results.values())))
    out=dict(direct=direct,arms=arms,gains=gains,tangent=tangent,derivative_error=float(t['error']),
             unchanged=contrast(a,dp.mat))
    if name!='equal':
        b=np.load(cc.folder/(j+'.npz'))['z']
        out.update(shifted=contrast(b,dp.mat),change=contrast(np.vstack([b,a]),np.hstack([dp.mat,-dp.mat])),
                   price=ws.pair(z['normal'],z['imposed'],arms,'normal','imposed'))
    return out

def score(data):
    pred=read('spin_forecasts')
    out={}
    for name,d in data.items():
        valid=lambda x:x['unchanged']['ok'] and not x['direct']['flags']
        def row(label,y,ok):
            ans={}
            for i,j in enumerate(dp.labels):
                v,e=y[i]
                a=pred[name][label][i]
                tol=(max(5,.2*abs(a)) if label=='imposed' else 10.) if i<2 else 3.
                result='reject' if not ok else ('descriptive' if i==3 else ('pass' if abs(v-a)<=tol else 'miss'))
                ans[j]=dict(value=v,se=e,forecast=a,result=result)
            print(name,label,np.round(y,2).ravel(),[v['result'] for v in ans.values()],flush=True)
            return ans
        def values(d):return np.array([d['direct'][j] for j in dp.labels])
        a=values(d)
        g=d['gains']['third']
        out[name]=dict(absolute=row('absolute',a,valid(d)),gain='reject' if not g['ok'] else ('pass' if g['value'][0]>0 else 'miss'))
        print(name,'gain',g['value'],g['ok'],'flags',d['direct']['flags'],flush=True)
        if name!='equal':
            b=values(data['equal'])
            y=np.column_stack([a[:,0]-b[:,0],np.hypot(a[:,1],b[:,1])])
            out[name]['spin_change']=row('spin_change',y,valid(d) and valid(data['equal']))
            y=np.array([d['change']['results'][j]['value'] for j in dp.labels])
            out[name]['imposed']=row('imposed',y,valid(d) and d['shifted']['ok'] and d['change']['ok'])
    return out

if __name__=='__main__':
    activate()
    if sys.argv[1]=='bank':bank(sys.argv[2])
    elif sys.argv[1]=='check':checks(sys.argv[2])
    elif sys.argv[1]=='score':
        d={n:assess(n) for n in labels}
        save(folder/'outcomes.json',d)
        save(folder/'tests.json',score(d))
