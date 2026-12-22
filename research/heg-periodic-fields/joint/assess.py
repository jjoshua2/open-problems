"""Energy differences on samples independent of all updates."""
from coupled import *
def objectives(m,y,params,key):
    w=[];e=[];sg=[]
    den=y[:,:,5]
    for k,t in params.items():
        if k==key:u,v=np.ones_like(den),den
        else:u,v=rel(m,t,y)
        w.append(u*u);e.append(v);sg.append(float(np.mean(u<0)))
    val=np.stack([leave(u*f)/leave(u) for u,f in zip(w,e)])
    return {k:dict(vsQ=err(val[0]-q),vsAlt=err(val[1]-q),vsJoint=err(val[2]-q),ess=u.mean()**2/np.mean(u*u),peak=u.max()/u.mean(),cross=a) for k,q,u,a in zip(params,val,w,sg)}
def evaluate_one(id):
    m=Parent(id);probe(m)
    steps=np.array([a['params'] for a in getj('steps'+id)])
    other=np.array([a['params'] for a in m.steps])
    pars=dict(start=m.p,alt=m.alt,joint=steps[-1],avg=steps.mean(0),altAvg=other.mean(0),first=steps[0],second=steps[1])
    stride=2 if m.n<=64 else 4 if m.n==74 else 6
    y=bank('j2'+id)[:,::stride]
    scores=objectives(m,y,pars,'joint')
    rec=dict(stride=stride,scores=scores)
    if id in ('F32','F30'):
        rec['replicate']=objectives(m,bank('f'+id)[:,::2],pars,'alt')
    if m.crystal:
        rec['projection']=proj(m.s,m.activate(steps[-1]),bank('j2'+id),getj('j2'+id)['seed']+47)
    store('compare'+id,rec)
    print(id,[(a,np.round(scores[a]['vsAlt'],3).tolist()) for a in list(pars)[2:]],'ess',np.round(scores['alt']['ess'],3),flush=True)
if __name__=='__main__':
    for id in sys.argv[1:]:
        while not (J/('j2'+id+'.json')).exists():time.sleep(1)
        evaluate_one(id)
