# SPDX-License-Identifier: Apache-2.0
"""Independent checks from the archived paired arms. No chain generation."""
import degree,derivative_check,follow42,extend,matched,audit
from kernel35 import *

def same(a,b):
    if isinstance(a,dict):
        assert a.keys()==b.keys()
        for j in a:same(a[j],b[j])
    elif isinstance(a,str) or isinstance(a,list) and (not a or isinstance(a[0],str)):
        assert a==b
    else:np.testing.assert_allclose(a,b,atol=1e-7,rtol=1.e-9)

def read(name):
    return json.loads(Path(name+'.json').read_text())

def scan(z):
    if isinstance(z,dict):
        for v in z.values():scan(v)
    else:assert np.isfinite(z) and z<0

if __name__=='__main__':
    degree.check()
    for k in development[:2]:derivative_check.check(k)
    for k in new+test:
        same(audit.compare(k),read('audit')[k])
        assert read('audit')[k]['flags']==(['pred overlap'] if k==far[1] else [])
    for k in new:
        same(matched.evaluate_case(k,np.load('matched/'+k+'.npz')['z']),read('matched')[k])
    for k in extend.cells:
        q=extend.summary(k,np.load('repeat/'+k+'_arms.npz')['z'])
        same(q,read('repeat')[k])
        assert (q['worst'][-1]>3)==(k==extend.cells[-1])
        same(build_model(k),dict(np.load(extend.model(k))))
    same(follow42.summary(np.load('follow/'+extend.cells[-1]+'_arms.npz')['z']),read('follow'))
    for name in ['pressure','repeat_pressure','follow_pressure','extra_pressure','smooth_pressure']:scan(read(name))
    for k in json.loads((old/'slope.json').read_text()):
        np.testing.assert_allclose(read('slope')[k]['frozen'][0],
                                   json.loads((old/'slope.json').read_text())[k]['frozen_state'],atol=1e-5)
    print('All archived contrast, cusp polynomial, derivative and screen checks passed.')
    for rows in read('true_cusp').values():
        for case in rows['smooth'].values():
            err=np.abs(np.asarray(case['slopes'])-case['target'])
            np.testing.assert_allclose(np.median(err),case['median_abs_error'])
            assert err.max()<2.e-5
    print('Contact probes passed.')
