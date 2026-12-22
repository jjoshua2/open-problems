"""Hold the core fixed and compare its profile optimum with a fixed compensated coupling."""
from run import *
def control(a,tag):
    rows=get('refineB90')['rows'];path=get('pathB90')
    names=['pathP30','P30fix','pathP50','P50fix','pathP05']
    pool=[path[k[4:]] if k.startswith('path') else rows[k] for k in names]
    ix=names.index('pathP30' if tag=='profileB90' else 'P50fix')
    z=bank(tag);e=z[:,:,5];x=z[:,:,7:].reshape(-1,162);t=np.array([h['t'] for h in pool]);off=np.array([h['offset'] for h in pool])
    W=[];K=[]
    for i in range(0,len(x),96):
        F=t@a.source(x[i:i+96]);v,d,_=gate2(F[:,:,0]+off,0)
        g=F[:,:,1:]*d[:,:,None]
        W.append(np.exp(2*(v-v[:,ix:ix+1])))
        K.append(5.e5/54/90**2*((g-g[:,ix:ix+1])**2).sum(-1))
    W=np.concatenate(W).T.reshape(-1,*e.shape);K=np.concatenate(K).T.reshape(-1,*e.shape)
    en=[leave(w*(e+r))/leave(w) for w,r in zip(W,K)]
    return dict(ess={k:w.mean()**2/(w*w).mean() for w,k in zip(W,names)},profile30=err(en[1]-en[0]),profile50=err(en[3]-en[2]),
        coreAtFixed=err(en[3]-en[1]),coreAtProfile=err(en[2]-en[0]),vsSharp=err(en[4]-en[0]),total=err(en[3]-en[0]))
if __name__=='__main__':
    a=initcase('B90')
    out={tag:control(a,tag) for tag in ('profileB90','U58B90')}
    print(out);put('profilecontrol',out)
