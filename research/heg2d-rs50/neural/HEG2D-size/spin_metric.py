# SPDX-License-Identifier: Apache-2.0
"""Test whether the low-rank result survives physical column rescaling."""
from spin_rank import *
def study():
    rd.register()
    out={}
    for name,d in read('spin26/rank').items():
        y=np.array(d['measurement']['derivative'])[-1,:3]
        k=d['measurement']['k']
        th=sr.theory(k)
        w=th['w']*th['S']
        a=th['exact'][0]
        model=np.stack([a,-a,np.zeros(8)])
        result={}
        for tag,x in [('unit',np.ones(8)),('kinetic',w**-.5),('relative',1/th['S'])]:
            met=metrics(y*x,model*x)
            direct=np.linalg.norm((y-model)*x,ord=2)/np.linalg.norm(y*x,ord=2)
            result[tag]=dict(values=met,operator_error=direct)
        out[name]=result
        print(name,*[np.round(r['values'][:2],4) for r in result.values()])
    return out
if __name__=='__main__':save('spin26/metric.json',study())
