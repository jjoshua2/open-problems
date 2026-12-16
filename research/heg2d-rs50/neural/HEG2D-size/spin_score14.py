# SPDX-License-Identifier: Apache-2.0
import spin14_input as rd
from spin_dense import run,name,read,save,dp
def compare():
    d=run.assess(name)
    valid=d['unchanged']['ok'] and not d['direct']['flags']
    pred=read('spin14_forecast')
    out={}
    for t in ['absolute','simple','imposed']:
        arm='change' if t=='imposed' else 'unchanged'
        ok=valid and d[arm]['ok'] and (t!='imposed' or d['shifted']['ok'])
        results={}
        for i,j in enumerate(dp.labels):
            v,se=d[arm]['results'][j]['value']
            f=pred[t][i]
            tol=3 if i==2 else (15 if t!='imposed' else max(5,.2*abs(f)))
            result='reject' if not ok else ('descriptive' if i==3 else ('pass' if abs(f-v)<=tol else 'miss'))
            results[j]=dict(forecast=f,value=v,se=se,result=result)
        out[t]=results
        print(t,[(round(s['forecast'],3),round(s['value'],3),round(s['se'],3),s['result']) for s in results.values()])
    g=d['gains']['third']
    out['flat']=dict(value=g['value'],result='reject' if not g['ok'] else ('pass' if g['value'][0]>0 else 'miss'))
    print(out['flat'])
    return dict(tests=out,diagnostics=d)
if __name__=='__main__':
    rd.activate()
    save(rd.root/'outcomes.json',compare())
