# SPDX-License-Identifier: Apache-2.0
"""Exploratory factorial study on the two fresh bridge archives."""
from bridge import np,measure,spectral,save,gain,stats,rhat
def run(tags):
    data=[np.load(f'archive/{s}.npz') for s in tags]
    z=np.concatenate([r['z'] for r in data])
    logs=np.concatenate([r['logs'] for r in data])
    def trial(d,a):
        y=measure(z[:,:,d-1],spectral*(a/d))
        y[:,:,0]-=logs
        return stats(y)
    u=trial(1,1)
    v=trial(2,1)
    w=trial(1,2)
    t=trial(2,2)
    y=t[1]-v[1]-w[1]+u[1]
    out={k:dict(energy=m[0],ess=m[3],peak=m[4],chain=m[5],rhat=rhat(m[1]),
                vs_short=gain(m,u),to_double=gain(t,m)) for k,m in zip(['short','map','amplitude','both'],[u,v,w,t])}
    from report import blocks,se
    delta=v[2]+w[2]-t[2]-u[2]
    out['interaction']=[v[0]+w[0]-t[0]-u[0],max(blocks(y),(len(delta)-1)*se(delta))]
    print(tags,[(k,round(m['ess'],3),round(m['chain'],3),np.round(m['vs_short'],2),np.round(m['to_double'],2)) for k,m in out.items() if k!='interaction'],out['interaction'])
    return out
if __name__=='__main__':
    save('split.json',dict(first=run(['bridge']),repeat=run(['repeat']),pooled=run(['bridge','repeat'])))
