# SPDX-License-Identifier: Apache-2.0
"""Scoring of four registered price predictions and exact separation of the interaction."""
from arc_results import read,locked,root,np,save
from arc_metric import law
from scipy.special import softmax
def split(data):
    # Per-arm normalized log weights and integrands. Keep the same draws in every arm.
    z=data.reshape(4,-1,2)
    np.testing.assert_allclose(z[3,:,0]+z[0,:,0],z[1,:,0]+z[2,:,0],atol=1e-8,rtol=0)
    p=softmax(z[:,:,0],axis=1)
    c=np.array([-1.,1.,1.,-1.])
    total=c@(p*z[:,:,1]).sum(1)
    cross=p.mean(0)@(c@z[:,:,1])
    return np.array([total,cross,total-cross])
def evaluate(name):
    lock=locked(name)
    results=read(name+'_results')['gains']
    z=np.load(root/(name+'_arms.npz'))
    rows={}
    cols=['interaction','fit','spectral','pair']
    modes=['geometric','fixed','linear']
    for j,arms in lock['pred'].items():
        r={'dense':36,'metric':42}.get(name,50)
        pred={m:law(read('gram'),int(j),arms,r,m) for m in modes}
        if name=='metric':
            for m in modes:
                for k in cols:np.testing.assert_allclose(pred[m][k],lock['prices'][j][m][k],atol=1e-9)
        vals={k:results[j+'_'+k] for k in cols}
        obs={k:d['value'][0] for k,d in vals.items()}
        use={k:d['admit'] for k,d in vals.items()}
        a=np.stack([z[j+'_'+t] for t in ['old','spectral','pair','fit']])
        v=split(a)
        np.testing.assert_allclose(v[0],obs['interaction'],atol=1e-8)
        se=np.std([split(np.delete(a,i,1)) for i in range(24)],axis=0,ddof=1)*23/np.sqrt(24)
        rows[j]=dict(obs=obs,use=use,pred=pred,split=v,se=se)
    out=dict(rows=rows)
    if name=='metric':
        def mae(k,m):return np.mean([abs(d['obs'][k]-d['pred'][m][k]) for d in rows.values() if d['use'][k]])
        scores={k:{m:mae(k,m) for m in modes} for k in cols}
        decisions={}
        def decide(ok,b):return 'reject' if not ok else ('pass' if b else 'miss')
        for k,v in scores.items():
            b=v['geometric']<min(1.,v['fixed'],v['linear']) if k=='interaction' else v['geometric']<2
            decisions[k]=decide(all(d['use'][k] for d in rows.values()),b)
        def sign(j):return rows[j]['obs']['interaction']>0
        decisions['switch']=decide(all(rows[j]['use']['interaction'] for j in ('24','28')),sign('24') and rows['28']['obs']['interaction']<0)
        out.update(scores=scores,decisions=decisions)
        print(scores,decisions)
    return out
def collect():return {n:evaluate(n) for n in ['far','dense','bridge','balance','metric']}
if __name__=='__main__':save(root/'prices.json',collect())
