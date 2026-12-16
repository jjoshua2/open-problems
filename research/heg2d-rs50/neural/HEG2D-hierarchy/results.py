# SPDX-License-Identifier: Apache-2.0
"""Fixed comparisons and split-chain duration check following followup.md."""
from transfer import *
from compact import simple
replicas=['21_P_21_0_20','21_P_21_0_10','26_P_13_13_20','26_P_13_13_10']
def compare(label):
    base,rows=load(label)
    out=summarize(dict(base=base,reference=evaluate(rows[1],reference),
                       simple=evaluate(rows[1],simple),half=evaluate(rows[0],simple)),'reference')
    b,pilot=load(label,slice(0,16))
    options=[(0.,0.)]
    scores=[]
    for d,r in zip([.5,1.],pilot):
        m=stats(evaluate(r,simple))
        gain,error=contrast(m,stats(b))
        scores.append([gain,error,m[3]])
        if m[3]>.1:options.append((gain-error,d))
    d=max(options,key=lambda o:o[0])[1]
    c,valid=load(label,slice(16,None))
    y=c if not d else evaluate(valid[int(d==1.)],simple)
    return dict(fixed=out,duration=d,pilot=scores,check=summarize(dict(base=c,chosen=y),'base')['chosen'])
if __name__=='__main__':
    results={s:compare(s) for s in test+replicas}
    save('results.json',results)
    for k,z in results.items():
        a=z['fixed']['simple']
        print(k,'vs base %+.2f±%.2f vs ref %+.2f±%.2f ESS %.3f peak %.4f half %+.2f±%.2f d %.1f check %+.2f±%.2f'%(*a['base'],*a['vs_control'],a['overlap'],a['peak'],*z['fixed']['half']['base'],z['duration'],*z['check']['base']))
