# SPDX-License-Identifier: Apache-2.0
from cell_cross import *
def make_hold():
    raw=json.loads((root/'hold_lock.json').read_text())
    t=get('hold',16,'old')
    m,l,f,s=next(pressure_data('hold'))
    g=dict(base=np.zeros(40),**raw['changes'])
    z={k:cost(*t,np.array(v)) for k,v in g.items()}
    pressure={k:press(l,f,s,vector(50,m,'old')+v) for k,v in g.items()}
    save(root/'hold_pressure.json',pressure)
    np.savez_compressed(root/'hold_cross.npz',**z)
def hold():
    z=dict(np.load(root/'hold_cross.npz'))
    p=json.loads((root/'hold_pressure.json').read_text())
    safe=safety('hold')
    a={k:describe(t) for k,t in z.items()}
    results={}
    def gain(k,j):
        return compare([z[j],z[k]],{0:1,1:-1},safe['ok'] and max(p[k],p[j])<0)
    for k in z:
        if k=='base':continue
        results[k]=gain(k,'base')
        if k.startswith('joint'):results[k+'_over_square']=gain(k,k.replace('joint','square'))
    decisions={}
    for k,d in results.items():
        print(k,np.round(d['value'],4),d['admit'])
        if k.startswith('joint_radial'):
            v=d['value'][0]
            decisions[k]='reject' if not d['admit'] else ('pass' if v>0 and ('over' in k or abs(v-.4)<=.4) else 'miss')
    return dict(arms=a,gains=results,safety=safe,decisions=decisions)
if __name__=='__main__':
    make_hold()
    save(root/'hold_results.json',hold())
