# SPDX-License-Identifier: Apache-2.0
"""Compare predictions using only admitted targets. Forecast errors are descriptive."""
from star_gauss import *
def aggregate(group):
    e={}
    uncertainty={'full':[],'stein':[]}
    for name,d in read(group).items():
        if 'transport' not in d:continue
        obs=read(name+'_results')['gains']
        t=d['transport']
        s=(d['stein'] if 'stein' in d else read(name[0]+'30_stein'))['gains']
        for i,k in enumerate(labels):
            if not (obs[k]['admit'] and s[k]['admit'] and t['source_diagnostics'][i]['admit']):continue
            tag='MA' if i<2 else k
            vals={a:v[i] for a,v in t['pred'].items()}
            vals.update(stein=s[k]['value'][0],osc=d['forecast']['osc'][i])
            for method,v in vals.items():
                e.setdefault(tag,{}).setdefault(method,[]).append(abs(v-obs[k]['value'][0]))
            if i<2:
                uncertainty['full'].append(t['source_diagnostics'][i]['value'][1])
                uncertainty['stein'].append(s[k]['value'][1])
    return dict(mae={tag:{k:np.mean(a) for k,a in m.items()} for tag,m in e.items()},
                se={k:np.mean(a) for k,a in uncertainty.items()},n=len(uncertainty['full']))
def exponent(a,b):
    def values(name):
        d=read(name+'_results')['gains']['interaction']
        assert d['admit']
        return d['value']
    x,y=values(a),values(b)
    log=np.log(fetch(b)[2]/fetch(a)[2])
    return [np.log(x[0]/y[0])/log,np.hypot(x[1]/x[0],y[1]/y[0])/abs(log)]
def summary():
    data=dict(second=aggregate('second'),third=aggregate('third'))
    data['exponents']={a+'_'+b:exponent(a,b) for a,b in [('s14','s30'),('t14','t30'),('s22','s42')]}
    data['new']={}
    for name in read('third'):
        g=read(name+'_gauss')
        a=g['gains']['time']
        b=g['shifts']
        good=all(b[k]['admit'] for k in labels[:3])
        data['new'][name]=dict(energy='reject' if not a['admit'] else ('pass' if a['value'][0]>0 else 'miss'),
            shift='reject' if not good else ('pass' if b['map']['value'][0]>0>b['amplitude']['value'][0]
                   and abs(b['interaction']['value'][0])<.2*g['pred'][0] else 'miss'))
    return data
if __name__=='__main__':
    d=summary()
    save(root/'summary.json',d)
    print(json.dumps(d,indent=1))
