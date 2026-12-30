"""Reconstitute the chain jackknives and replay a fixed subsample with all edges."""
import numpy as np, json, base64, pathlib, sys
from pilot import bind,draw,act
from compare import observe,C,STEPS,EDGES,log
def report(stage,n,m,arm):
    a=stage['arms'][str(arm)]
    sums=np.asarray(a['chains'])
    def values(t):
        k=t[...,0]/t[...,1]; b=t[...,2]/t[...,3]; c=t[...,4]/t[...,5]
        return np.stack([(c-k)*1.e6/n,(c-b)*1.e6/n,(c+m)/n],axis=-1)
    mu=values(sums.sum(0))
    rep=values(sums.sum(0)-sums)
    np.testing.assert_allclose(mu,np.array(a['values'])[[3,4,2]],atol=1.e-7)
    return mu,rep
def audit(n):
    path=pathlib.Path(f'result{n}.json')
    data=path.read_bytes()
    # Chunk by records for direct archiving from plain workflow logs.
    for i in range(0,len(data),1600):
        print('DATA',i,base64.b64encode(data[i:i+1600]).decode(),flush=True)
    f=json.loads(data)
    t,m,s,w=bind(n)
    parent=np.array(f['parent'])
    stages=f['stages'][1:]
    assert len(stages)==2
    result={}
    for arm in (1,2,3):
        u=[report(a,n,m,arm) for a in stages]
        avg=(u[0][0]+u[1][0])/2
        se=np.sqrt(sum(v.std(0)**2*(C-1) for _,v in u))/2
        # Subtract paired changes, since each arm can finish a different
        # number of rows per chain. Chain IDs share a start and stream.
        d=[report(a,n,m,3) for a in stages]
        dk=np.mean([x[0][0]-y[0][0] for x,y in zip(u,d)])
        sk=np.sqrt(sum((x[1][:,0]-y[1][:,0]).std()**2*(C-1) for x,y in zip(u,d)))/2
        result[arm]=dict(estimate=avg,se=se,vs3=[dk,sk])
        log('AVERAGE',n=n,arm=arm,**result[arm])
    exact=[]
    for stage in stages:
        # Regenerate the identical base draws. Preserve every result.
        r,x,stats=draw(n,C,stage['seed'],STEPS)
        rows=x[:,:8,:].transpose(1,0,2).reshape(-1,n)
        for arm in (1,2,3):
            if arm==2:
                # Arm 1 omits only diagonal extras. Both use the very
                # same local coordinates, so check their agreement too.
                direct=act(rows,f['pc'],arm,0,11)
                diff=abs(direct[:,:15]-base[:,:15]).max()
                assert diff<1.e-9
            elif arm==1:
                direct=base=act(rows,f['pc'],arm,0,11)
            else:direct=act(rows,f['pc'],arm,0,11)
            assert np.max(abs(direct[:,1]/direct[:,0]+m-r[:,:8,0].T.reshape(-1)))<1.e-4
            shift=abs(direct[:,54:]-direct[:,27:31]).max()
            assert shift<1.e-5
            # Use unadjusted H images since no edges were sampled.
            wgt=np.asarray(f['models'][str(arm)]['weights'])
            x0=direct[:,:27]; y0=direct[:,27:54]
            x1=x0@wgt; y1=y0@wgt
            x2=x0@parent; y2=y0@parent
            e=(x1@y1)/(x1@x1)
            e0=(x2@y2)/(x2@x2)
            h=y1-e*x1
            entry=dict(seed=stage['seed'],arm=arm,rows=len(rows),drift=shift,
                       delta=(e-e0)*1.e6/n,energy=(m+e)/n,variance=h@h/(x1@x1))
            exact.append(entry)
            log('DIRECT',**entry)
    log('SUMMARY',n=n,result=result,replay=exact)
if __name__=='__main__':audit(int(sys.argv[1]))
