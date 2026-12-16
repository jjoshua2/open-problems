# SPDX-License-Identifier: Apache-2.0
"""One longer equilibration check, excluded from every primary aggregate."""
from adjust_score import *
import adjust_ablate as aa
name='newlong'
seed=1792900
warmup=14400
def starts():
    out={}
    for key in ['shape_dual','shape_dual_over_shape','eb_dual_over_eb']:
        v=np.array([read(k+'_report')['gains'][key]['splits'] for k in ['new50','new50b']])
        x=v[:,:,0].mean(0)
        s=np.linalg.norm(v[:,:,1],axis=0)/2
        out[key]=dict(splits=np.column_stack([x,s]),z=(x[::2]-x[1::2])/np.hypot(s[::2],s[1::2]))
    return out
def stress():
    q=read(name+'_report')['gains']
    g=read(name+'_ablate')
    def pass2(v):return bool(v['admit'] and v['value'][0]>2*v['value'][1])
    return dict(original_starts=starts(),total=pass2(q['shape_dual']),increment=pass2(q['shape_dual_over_shape']),
                advantage_over_scalar=pass2(g['shape_beyond_scalar']))
if __name__=='__main__':
    if '--sample' in sys.argv:
        data,rates=cell26.draw(params(False,50,True),seed,warmup)
        assert np.isfinite(data).all() and rates[:,0].min()>0
        print(name,rates.mean(0),flush=True)
        np.savez_compressed(root/(name+'.npz'),data=data,rates=rates,seed=seed,tri=False,r=50,warmup=warmup)
        evaluate(name)
    baseline(name)
    build(name)
    make(name)
    save(root/(name+'_report.json'),report(name))
    aa.build_ablation(name)
    save(root/(name+'_ablate.json'),aa.result(name))
    save(root/'stress.json',stress())
    print(stress())
