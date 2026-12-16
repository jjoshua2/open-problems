# SPDX-License-Identifier: Apache-2.0
"""Independent starts, paired comparisons between two reweighted estimates."""
from replay import *
def contrast(a,b):
    def parts(y):
        w=weights(y[:,:,0])
        e=y[:,:,1]
        m=(w*e).sum()
        z=w*w.size*(e-m)
        loo=(m-(w*e).sum(1))/(1-w.sum(1))
        return m,z,loo
    m,z,v=[i-j for i,j in zip(parts(a),parts(b))]
    se=max((len(v)-1)*sem(v),*(sem(z.reshape(-1,j).mean(1)) for j in (10,20,40,80,160,320) if j<=z.shape[1]))
    return [float(m),se]
def evaluate():
    result={}
    for s in order:
        z=np.load(root/f'series_{s}.npz')
        row=dict(local_minus_box=contrast(z['local1_old'],z['box1_old']),
                 two_minus_fixed=contrast(z['local1_two'],z['local1_old']))
        result[s]=row
        print(s,'local-box and two-fixed',np.round([row['local_minus_box'],row['two_minus_fixed']],3).ravel())
        path=root/f'repeat_{s}.npz'
        if not path.exists():continue
        d=dict(np.load(path))
        base=d.pop('base')
        row.update(seed=int(d.pop('seed')),checkpoint=str(d.pop('sha')),rates=d.pop('rates').mean(0).tolist(),
                   base=float(base[:,:,1].mean()),base_rhat=rhat(base[:,:,1]))
        for k,y in d.items():
            assert y.shape==base.shape==(32,320,2) and np.isfinite(y).all()
            row[k]=measure(y,base)
            if k!='fixed':row[k+'-fixed']=contrast(y,d['fixed'])
        if s.startswith('74_'):
            a=np.load(root/f'point_{s}.npy')
            b=d['fixed'][:,::4]
            np.testing.assert_allclose(a[:,:,0],b[:,:,0],rtol=0,atol=1.e-10)
            row['point']=measure(a,base[:,::4])
            row['integrated_subset']=measure(b,base[:,::4])
            row['point-integrated']=contrast(a,b)
        print('fresh',s,np.round([row['fixed']['delta'],row['fixed']['se'],row['fixed']['overlap'],*row['two-fixed']],4))
    return result
if __name__=='__main__':
    res=evaluate()
    path=root/'replication.json'
    if '--write' in sys.argv:path.write_text(json.dumps(res,indent=2,allow_nan=False))
    else:
        def check(a,b):
            if isinstance(a,dict):
                assert a.keys()==b.keys()
                for k in a:check(a[k],b[k])
            elif isinstance(a,str):assert a==b
            else:np.testing.assert_allclose(a,b,atol=1.e-8,rtol=0)
        check(res,json.loads(path.read_text()))
