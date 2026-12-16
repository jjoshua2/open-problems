# SPDX-License-Identifier: Apache-2.0
"""Retrospective tests of the gradient discarded by the stationarity assumption."""
from arc_metric import *
from arc_results import read

def gradients():
    return {str(j):response(*move(bank('tilt',j),extrapolate(j)))[0][:10] for j in [16,20]}
def probe():
    L,R=[np.array(read('gram')[str(i)]) for i in (16,20)]
    lam,V=eigh(R,L)
    d,e=[np.array(read('gradients')[str(i)]) for i in (16,20)]
    out={}
    for name,vals in read('prices').items():
        r={'metric':42,'dense':36}.get(name,50)
        rows={}
        for j,row in vals['rows'].items():
            if not all(row['use'].values()):continue
            arms=locked(name)['pred'][j]
            m=(int(j)-16)/4
            a=np.r_[np.full(4,np.sqrt(50/r)),np.full(6,50/r)]
            x,y=[a*(np.array(arms[k]['b'][:10])-arms['old']['b'][:10]) for k in ('spectral','pair')]
            errors=np.array([row['obs'][k]-row['pred']['geometric'][k] for k in ['spectral','pair','fit']])
            # Covectors transported parallel to the SPD geodesic.
            g0=L@V@(lam**(m/2)*(V.T@d))
            g1=L@V@(lam**((m-1)/2)*(V.T@e))
            paths=dict(zero=d*0,freeze=d,parallel=g0,parallel20=g1,secant=d+m*(e-d),both=g0+m*(g1-g0))
            rows[j]={key:errors+np.stack([x,y,x+y])@g*np.sqrt(50/r) for key,g in paths.items()}
        out[name]={key:dict(mae=np.mean(np.abs([w[key] for w in rows.values()]),axis=0),
                            bias=np.mean([w[key] for w in rows.values()],axis=0)) for key in paths}
        print(name,len(rows),{key:np.round(v['mae'],2).tolist() for key,v in out[name].items()})
    return out
if __name__=='__main__':
    save(root/'gradients.json',gradients())
    save(root/'residual.json',probe())
