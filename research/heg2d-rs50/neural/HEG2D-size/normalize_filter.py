# SPDX-License-Identifier: Apache-2.0
"""Factorial intervention at fixed nodes on previously saved rows."""
import convention, action, check_action, plasma, crossed
from base import *
from size_eval import delta_fn
from audit import diag
labels=['29','37','42','37pol']
names=['ref','normalized','filter','joint']
def shifts(label):
    prior=action.shifts
    folder,k=plasma.cases[label]
    _,fn,c=convention.case(folder)
    phi=delta_fn({'normalized':c['normalized']},c['locked'])
    def compute(x,key):
        assert key==k
        def stack(a,b):
            p=a[...,0]
            q=b[...,3]
            return np.stack([p*0,p,q,p+q],axis=-1)
        return tuple(stack(a,b) for a,b in zip(phi(x,key),prior(x,key)))
    return compute
def report(label,generate=False):
    d=plasma.compare(label,generate,shifts(label),names,'normalized')
    z=np.load('normalized/'+label+'.npz')['z'].transpose(2,0,1,3)
    folder,k=plasma.cases[label]
    np.testing.assert_allclose(z[2],np.load('action/'+label+'.npz')['z'][:,:,3],atol=1.e-7)
    np.testing.assert_allclose(z[1],np.load('convention/'+folder+'.npz')['z'][:,:,2,1],atol=1.e-7)
    d['after']=plasma.record(z[3],z[1])
    d['mix']=diag(z,{0:-1,1:1,2:1,3:-1})
    print(label,d['after']['value'],d['after']['pass_stats'],d['mix']['value'],flush=True)
    return d
def check(label):
    original=action.shifts,action.which,check_action.load
    fn=shifts(label)
    # Use the same compression path as check_action. Separate full gradient check is
    # already done for the unchanged filter. Put that column at 3 for the JAX test.
    def shifted(x,k):
        return tuple(t[...,[0,1,3,2]] for t in fn(x,k))
    try:
        if label=='37pol':check_action.load=crossed.load
        action.shifts=shifted
        action.which=lambda k:['ref','normalized','joint','filter']
        return check_action.screen(label)
    finally:action.shifts,action.which,check_action.load=original
if __name__=='__main__':
    save('normalized.json',{name:report(name,True) for name in labels})
    save('norm_checks.json',{name:check(name) for name in labels})
