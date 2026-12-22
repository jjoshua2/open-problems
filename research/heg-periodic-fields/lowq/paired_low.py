"""Use new endpoint samples with known guide densities. Positive changes mean savings."""
from kernels import *
def check(tag,id,stride=1):
    a=setup_case(id);pool=read('fit'+id)
    end='profileB90' if a.n==54 else 'P30'+id
    def earlier(tag):
        row=get('verify'+tag)['row']
        return dict(t=a.convert(row['t']),offset=row['offset'])
    pool['previous']=earlier(end);pool['parent']=dict(t=a.t,offset=a.offset)
    if id=='B90':pool['fixed']=earlier('U58B90')
    target='previous';mu=0.
    if id in ('B90','S114') and (dst/('step'+id+'.json')).exists():pool['stepped']=read('step'+id)
    if tag.startswith('slope'):
        target='stepped';pool[target]=read('step'+id);mu=read(tag)['c']
    elif tag.startswith('mix'):
        meta=read(tag);target=meta['key'];mu=meta['c']
    elif tag.startswith('dir'):target=tag[3:6]
    elif tag.startswith('guide'):mu=500.
    elif tag.startswith(('matched','pilot','alt')):mu=read(tag)['c']
    keys=list(pool);idx=keys.index(target);t=np.array([pool[k]['t'] for k in keys]);c=np.array([pool[k]['offset'] for k in keys])
    y=bank(tag)[:,::stride];e=y[:,:,5];x=y[:,:,7:].reshape(-1,a.n*a.d);W=[];K=[]
    w0=1/(mu+y[:,:,3]) if mu else np.ones_like(e);w0/=w0.mean()
    for i in range(0,len(x),64):
        F=t@a.source(x[i:i+64]);z,d,_=gate2(F[:,:,0]+c,0);g=F[:,:,1:]*d[:,:,None]
        W.append(np.exp(2*(z-z[:,idx:idx+1])))
        K.append(5.e5/a.n/a.r**2*((g-g[:,idx:idx+1])**2).sum(-1))
    W=np.concatenate(W).T.reshape(-1,*e.shape)*w0;K=np.concatenate(K).T.reshape(-1,*e.shape)
    E={k:leave(w*(e+h))/leave(w) for k,w,h in zip(keys,W,K)}
    ref=E['P30']
    ans={k:dict(vsEndpoint=err(E[target]-E[k]),vsP30=err(ref-E[k]),vsPrevious=err(E['previous']-E[k]),vsParent=err(E['parent']-E[k]),
             ess=w.mean()**2/(w*w).mean(),peak=w.max()/w.mean()) for k,w in zip(keys,W)}
    if 'stepped' in E:ans['stepped']['vsMixed']=err(E['coupled' if id=='B90' else 'big']-E['stepped'])
    write('pair'+tag,dict(rows=ans,stride=stride,target=target,guide=mu))
    print(tag,[(k,np.round(ans[k]['vsP30'],4).tolist()) for k in ('P05','P15','P50','swapR','addR','addG13','coupled','wide','big')],flush=True)
if __name__=='__main__':
    for z in sys.argv[1:]:
        tag,id,st=z.split('/');check(tag,id,int(st))
