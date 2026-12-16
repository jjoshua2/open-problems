# SPDX-License-Identifier: Apache-2.0
"""A stress test of transporting cost ratios along the same normalized path."""
import spin_split as ss, wave_width as ww
from spin_split import read,save,box,dp,np,mb
def audit():
    cases={'test29':['29s','29','blind','29x','test12','test08'],
           'test37':['37s','37','37x','test10p'],'test12':['test08','29s'],'test10p':['37s']}
    out={}
    for name,others in cases.items():
        d=ss.info(name)
        assert d['normal']['ok']
        n,r,u,L=box(mb.cases[name][1])
        t=d['tangent']
        c,s,a=[np.array(t[j])[:,0] for j in ('cost','slope','alpha')]
        b=(s+c*a[-1])/c[2]
        for dest in others:
            e=ss.info(dest)
            k=mb.cases[dest][1]
            if dest in ['29s','37s','29','37','blind','29x','37x']:
                _,p=ss.liquid.model(dest)
                for j,v in ss.wf.trial(k)[1].items():
                    np.testing.assert_allclose(v,p[j],atol=1e-11,rtol=1e-10)
            assert e['normal']['ok'] and box(k)[0]==n
            v=np.array([e['normal'][j]['value'] for j in dp.labels])
            h=np.log(box(k)[1]/r)
            I=ww.price(k,box(k)[1],'quadrature')
            base=I*c/c[2]
            diff=I*h*b
            P=np.array([1.,-1.,0.,0.])
            drift=P*(P@diff/2)
            rec=dict(target=v,constant=base,tangent=base+diff,projected=base+drift,
                     ratio_slope=b,log_step=h)
            out[name+'_'+dest]=rec
            print(name,dest,np.round(b[:2],2),*[np.round(y[:2],1) for y in (v[:,0],base,base+diff,base+drift)])
    def mae(rows,j):return np.mean([abs(o[j][:2]-o['target'][:2,0]) for o in rows])
    summary={}
    for label,rows in [('near',[o for o in out.values() if abs(o['log_step'])<.5]),('far',[o for o in out.values() if abs(o['log_step'])>=.5])]:
        summary[label]=dict(count=len(rows),**{j:mae(rows,j) for j in ['constant','tangent','projected']})
    print(summary)
    return dict(rows=out,summary=summary)
if __name__=='__main__':save('spin26/path.json',audit())
