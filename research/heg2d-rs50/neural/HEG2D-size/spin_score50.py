# SPDX-License-Identifier: Apache-2.0
"""Second prospective test, plus matched-start controls."""
from spin_fifty import *
from spin_mix import probe
def compare():
    d=run.assess(name)
    mix=probe(name)
    valid=d['unchanged']['ok'] and not d['direct']['flags']
    pred=read('spin50_forecast')
    out={}
    for t in ['absolute','simple','imposed']:
        arm='change' if t=='imposed' else 'unchanged'
        ok=valid and d[arm]['ok'] and (t!='imposed' or d['shifted']['ok'])
        results={}
        for i,j in enumerate(dp.labels):
            v,se=d[arm]['results'][j]['value']
            f=pred[t][i]
            tol=3 if i==2 else (10 if t!='imposed' else max(5,.2*abs(f)))
            result='reject' if not ok else ('descriptive' if i==3 else ('pass' if abs(f-v)<=tol else 'miss'))
            results[j]=dict(forecast=f,value=v,se=se,result=result)
        out[t]=results
        print(t,[(np.round([s['forecast'],s['value'],s['se']],2),s['result']) for s in results.values()])
    for label,ok,v in [('flat',d['gains']['third']['ok'],d['gains']['third']['value']),
                       ('quarter',mix['flat']['0.25']['ok'],mix['flat']['0.25']['gain']['value'])]:
        out[label]=dict(value=v,result='reject' if not ok else ('pass' if v[0]>0 else 'miss'))
        print(label,out[label])
    return dict(tests=out,diagnostics=d,mix=mix)
if __name__=='__main__':
    activate()
    save(root/'outer_results.json',compare())
