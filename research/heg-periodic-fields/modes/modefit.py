from study_modes import *
dress=library('dress')
def develop(item,full=False):
    g,v,x,e,G,_=old(item,6 if not full else 3)
    h=x.shape[:2];n=h[0]//2*h[1]
    ids=np.arange(0 if full else 17,23)
    tag='joint' if full else 'fit'
    sh=1e-5
    vs=v+sh*np.eye(len(v))[ids]
    r,t=evals(g,x[:h[0]//2],e[:n],G[:n],v,vs,dress)
    O=(r-1)/sh;T=r*(t-e[:n,None])/sh
    O-=O.mean(0);de=e[:n]-e[:n].mean()
    A=O.T@(T+O*de[:,None])/n
    A=.5*(A+A.T);f=O.T@de/n
    models={};pred={}
    def fit(label,j,shift=.003):
        k=np.where(np.isin(ids,j))[0]
        a=A[np.ix_(k,k)]
        D=np.maximum(np.diag(a),.001)**.5
        a=a/D/D[:,None]
        reg=max(shift,shift-np.linalg.eigvalsh(a).min())
        u=-np.linalg.solve(a+reg*np.eye(len(a)),f[k]/D)/D
        step=np.zeros(len(v));step[ids[k]]=u
        sd=(O@step[ids]).std()
        if sd>.12:step*=.12/sd
        models[label]=v+step
        pred[label]=[-2*step[ids]@f-step[ids]@A@step[ids],sd,reg]
    if not full:
        for k,key in enumerate(('spin','charge','raw','projected','resSpin','transverse')):fit(key,[17+k])
        models['literalRes']=v-.025*np.eye(len(v))[19]
    else:
        fit('old',range(17))
        fit('oldCharge',[*range(17),18])
        fit('oldSpin',[*range(17),17])
        fit('oldBoth',range(19))
    fit('both',[17,18])
    fit('dressed',range(17,23))
    fit('all',range(23))
    fit('compact',[*range(17),18,20,21,22])
    X=x[h[0]//2:]
    r,t=evals(g,X,e[n:],G[n:],v,list(models.values()),dress)
    result=report(X,e[n:],r,t,models)
    for k in models:
        u=result[k]
        u['v']=models[k].tolist()
        if k in pred:u['prediction']=pred[k]
    save(tag+item,dict(n=n,ref=v.tolist(),models=result))
    print(tag,item,[(k,np.round([*a['gain'],a['ess']],4).tolist()) for k,a in result.items()],np.round(models['all'][17:],6),flush=True)
if __name__=='__main__':
    for i in sys.argv[1:]:develop(i.strip('+'),i.endswith('+'))
