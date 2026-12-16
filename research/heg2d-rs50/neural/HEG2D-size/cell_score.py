# SPDX-License-Identifier: Apache-2.0
"""Keep all rejection flags and separate the two different interactions."""
from cell_bank import *
from arc_metric import law
from arc_results import read
def safety(name):
    tri,r,a,s,p,q=source(name)
    x=a[:,:,2:54].reshape(24,80,26,2)
    star=geometry(tri)[2]
    mode=rhat((abs(np.exp(2j*np.pi*x@star.T).mean(2))**2).mean(2))
    prop=describe(np.stack([p*0,p],axis=-1))
    return dict(ok=bool(q[:,0].min()>0 and mode<=1.05 and prop['ok']),mode=mode,move=q[:,0].min(),prop=prop)
def compare(z,c,ok):
    v=diag(z,c)
    v['admit']=bool(ok and valid(v) and all(describe(z[i])['ok'] for i in c))
    return v
def report(name):
    z=dict(np.load(root/(name+'_arms.npz')))
    tri,r,*_=source(name)
    physical=json.loads((root/(name+'_checks.json')).read_text())
    sam=safety(name)
    ok=sam['ok'] and max(physical['pressure'].values())<0
    a={k:describe(v) for k,v in z.items()}
    print(name,'sampler',sam['ok'],sam['mode'],'arms rejected',[k for k,d in a.items() if not d['ok']])
    gains={}
    def contrast(keys,c):
        return compare([z[k] for k in keys],{i:d for i,d in enumerate(c) if d},ok)
    if 's4_4' in a:
        for k,c in zip(labels,mat):
            gains[k]=contrast(['s4_4','s8_4','s4_8','s8_8'],c)
            print(k,np.round(gains[k]['value'],3),gains[k]['admit'])
    js=sorted([k.split('_')[0] for k in a if k.endswith('_fit')])
    errors={}
    cols=['interaction','fit','spectral','pair']
    modes=['geometric','fixed','linear']
    for m in js:
        keys=[m+'_'+s for s in ['old','spectral','pair','fit']]
        for tag,k in zip(cols[1:],[3,1,2]):
            gains[m+'_'+tag]=contrast([keys[0],keys[k]],[1,-1])
        gains[m+'_interaction']=contrast(keys,[-1,1,1,-1])
        if '16_old' in a:gains[m+'_net']=contrast(['16_old',keys[3]],[1,-1])
        arms={tag:dict(b=vector(r,int(m),tag)) for tag in ['old','spectral','pair','fit']}
        pred={h:law(read('gram'),int(m),arms,r,h) for h in modes}
        obs={k:gains[m+'_'+k]['value'][0] for k in cols}
        errors[m]={k:{h:obs[k]-pred[h][k] for h in modes} for k in cols}
        if r==42:
            for h in modes:
                for k in cols:np.testing.assert_allclose(pred[h][k],locked('metric')['prices'][m][h][k],atol=1e-9)
        print(m,round(a[m+'_fit']['ess'],3),*[np.round(gains[m+'_'+k]['value'],3).tolist() for k in cols], [k for k in cols if not gains[m+'_'+k]['admit']])
    def decision(ready,passed):return 'reject' if not ready else ('pass' if passed else 'miss')
    scores={}
    decisions={}
    for k in cols:
        if not js:break
        use=[m for m in js if gains[m+'_'+k]['admit']]
        if not use:continue
        q={h:np.mean([abs(errors[m][k][h]) for m in use]) for h in modes}
        scores[k]=dict(mae=q,used=use)
        decisions[k]=decision(len(use)==9,q['geometric']<(min(1,q['fixed'],q['linear']) if k=='interaction' else 2))
    if '24_interaction' in gains and '28_interaction' in gains:
        l,h=gains['24_interaction'],gains['28_interaction']
        decisions['switch']=decision(l['admit'] and h['admit'],l['value'][0]>0>h['value'][0])
    if 'interaction' in gains:
        v=gains['interaction']
        decisions['power']=decision(v['admit'],abs(v['value'][0]-150*(10/r)**(4/3))<3)
    print(decisions,{k:np.round(list(s['mae'].values()),3).tolist() for k,s in scores.items()})
    return dict(safety=sam,arms=a,gains=gains,errors=errors,scores=scores,decisions=decisions)
if __name__=='__main__':
    for n in sys.argv[1:]:save(root/(n+'_results.json'),report(n))
