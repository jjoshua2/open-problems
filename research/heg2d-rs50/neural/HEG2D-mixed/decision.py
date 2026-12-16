# SPDX-License-Identifier: Apache-2.0
"""Retrospective holdouts by whole cells and out-of-pilot policy comparisons."""
from data import *
from forecast import predict,laws


def score(d):
    ref=np.array([v['actual']['both'][0] for v in d.values()])
    out={}
    for name in ['density','spin','shell','always_long','always_short','pilot']:
        q=np.array([v[name] for v in d.values()])
        x=np.array([[v['actual'][j][0] for j in keys] for v in d.values()])
        scale=np.array([150*(10/dims(k)[1])**(4/3) for k in d])
        loss=np.maximum(0,ref)-ref*(q[:,-1]>0)
        out[name]=dict(mae=np.mean(abs(q-x),axis=0) if not name.startswith('always') else [],
                       scaled_mae=np.mean(abs(q-x)/scale[:,None],axis=0) if not name.startswith('always') else [],
                       correct=((q>0)==(x>0)).sum(0) if not name.startswith('always') else [],
                       mistakes=[k for k,v in zip(d,loss) if v>0],
                       mean_regret=loss.mean())
    return out


def folds():
    result={}
    for mode in ['size','density','small_to_large','new']:
        d={}
        for k in (targets if mode=='new' else old[0]):
            if mode=='small_to_large' and dims(k)[0]<30:continue
            train=[a for a in old[0] if (mode=='new' or
                mode=='small_to_large' and dims(a)[0]<30 or
                mode=='size' and dims(a)[0]!=dims(k)[0] or
                mode=='density' and dims(a)[1]!=dims(k)[1])]
            actual=new[k]['splits']['validation'] if mode=='new' else old[1][k]
            pilot=new[k]['splits']['pilot'] if mode=='new' else old[0][k]
            item=dict(actual={j:actual[j] for j in keys},pilot=[pilot[j][0] for j in keys],
                      always_long=[1]*4,always_short=[-1]*4)
            item.update({m:predict(train,k,m) for m in ['density','spin','shell']})
            item['interaction_laws']=laws(train,k)
            item['residual']={m:np.array(item[m])-[actual[j][0] for j in keys] for m in ['density','spin','shell','pilot']}
            item['regret']={m:max(0,actual['both'][0])-float(item[m][-1]>0)*actual['both'][0]
                            for m in ['density','spin','shell','pilot','always_long','always_short']}
            d[k]=item
        errors={j:np.mean([abs(v['interaction_laws'][j][0]/v['actual']['interaction'][0]-1)
                          for v in d.values()]) for j in next(iter(d.values()))['interaction_laws']}
        result[mode]=dict(summary=score(d),law_fractional_errors=errors,cells=d)
        print(mode,[(k,len(v['mistakes']),round(v['mean_regret'],2)) for k,v in score(d).items()],errors)
    return result


def policy(k):
    if k in old[0]:
        b,rows=archived(k)
    else:
        b,rs,_=fresh(k)
        rows=rs[2:]
    cut=len(b)//2
    pilot=select(rows[1],slice(cut))
    a=solve(pilot)
    pair=solve(pilot,True)
    coefs=dict(spectral=spectral,reciprocal=reciprocal(dims(k)[1]),pair=pair,response=a,
               zero=np.zeros(4))
    ys=dict(start=b,short=evaluate(rows[0],spectral/2))
    ys.update({name:evaluate(rows[1],c) for name,c in coefs.items()})
    def valid(t):return t[3]>=.15 and t[5]<=.25
    t={j:stats(v[:cut]) for j,v in ys.items()}
    v={j:stats(z[cut:]) for j,z in ys.items()}
    def utility(key):
        if not valid(t[key]):return -np.inf
        m,e=gain(t[key],t['start'])
        return m-e
    pick=max(['start','short','spectral','reciprocal','response'],key=utility)
    oracle=min((j for j in v if valid(v[j])),key=lambda j:v[j][0])
    v.update(stop=v[pick],oracle=v[oracle])
    return dict(choice=pick,oracle=oracle,a=a,pair=pair,eig=np.linalg.eigvalsh(matrix(a)),
                arms={j:dict(saving=gain(m,v['start']),regret=gain(v['oracle'],m),
                             vs_reciprocal=gain(m,v['reciprocal']),vs_response=gain(m,v['response']),
                             ess=m[3],peak=m[5],valid=valid(m)) for j,m in v.items()})


if __name__=='__main__':
    new=json.loads(Path('new.json').read_text())
    save('holdouts.json',folds())
    d={k:policy(k) for k in list(old[0])+targets}
    save('policies.json',d)
    for k,v in d.items():
        print(k,v['choice'],v['oracle'],np.round(v['eig'],3),[j for j,y in v['arms'].items() if not y['valid']])
    for cells in [list(old[0]),targets]:
        for a in d[cells[0]]['arms']:
            z=[d[k]['arms'][a] for k in cells if d[k]['arms'][a]['valid']]
            print(a,len(z),np.round([np.mean([v[j][0] for v in z]) for j in ['saving','regret']],2))
