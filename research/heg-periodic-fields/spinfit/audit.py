"""Paired tests on samples drawn from newly fitted states. Positive is lower energy than reference."""
from run import *
def evaluate(id,tag,stride):
    a=initcase(id);m=model(a)
    z=bank(tag)[:,::stride];e=z[:,:,5];sh=e.shape
    x=z[:,:,7:].reshape(-1,a.n*a.d)
    orig=get('verify'+tag)['row']
    pool=dict(own=orig,parent=dict(t=a.t,offset=a.offset))
    stage=get('screen'+id)['rows']
    if a.d==3:
        pool['U58']=get('verifyU58B90')['row'];pool['D50']=stage['D50'];pool['D45']=stage['D45']
    else:
        pool['P30']=stage['P30'];pool['P05']=stage['P05'];pool['P50']=stage['P50']
    for k,v in get('path'+id).items():pool['path'+k]=v
    for k in ('P30' if a.d==2 else 'D50','gaussian','full5.0','long','long+peak+hole'):
        pool['block'+k]=get('refine'+id)['rows'][k]
    t=np.array([v['t'] for v in pool.values()]);c=np.array([v['offset'] for v in pool.values()])
    w=[];kin=[]
    for i in range(0,len(x),64):
        vals=t@a.source(x[i:i+64])
        u,d,_=gate2(vals[:,:,0]+c,0);g=vals[:,:,1:]*d[:,:,None]
        w.append(np.exp(2*(u-u[:,:1])));kin.append(m.K*((g-g[:,:1])**2).sum(-1))
    W=np.vstack(w).T.reshape(-1,*sh);K=np.vstack(kin).T.reshape(-1,*sh)
    scores={};rows={}
    for name,u,h in zip(pool,W,K):
        scores[name]=leave(e)-leave(u*(e+h))/leave(u)
        rows[name]=dict(gain=err(scores[name]),ess=u.mean()**2/(u*u).mean(),peak=u.max()/u.mean())
    pairs=[('block'+k,'block'+('P30' if a.d==2 else 'D50')) for k in ('gaussian','full5.0','long','long+peak+hole')]
    pairs+=[('pathP30','pathP05'),('pathP30','pathP50')]
    if a.d==3:pairs+=[('U58','D50'),('D50','D45'),('pathP30','U58')]
    else:pairs+=[('P30','P05'),('P30','P50'),('pathP30','P30')]
    contrasts={u+'-'+v:err(scores[u]-scores[v]) for u,v in pairs}
    put('audit'+tag,dict(rows=rows,extra=contrasts,stride=stride))
    print(tag,[(k,np.round(v,4).tolist()) for k,v in contrasts.items()],flush=True)
if __name__=='__main__':
    for id,tag,s in [('B90','U58B90',1),('B90','D50B90',1),('S74','P30S74',1),('S114','repeatS114',2)]:evaluate(id,tag,s)
