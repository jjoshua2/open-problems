# SPDX-License-Identifier: Apache-2.0
"""Decisions on locked contrasts. Positive means lower energy in the second state."""
from first_core import *
def read(k):return json.loads((folder/(k+'.json')).read_text())
def average(rows):
    x,y=np.array([v['value'] for v in rows]).T
    return dict(value=[x.mean(),np.linalg.norm(y)/len(y)],admit=all(v['admit'] for v in rows))
def summary():
    def strong(d,s=1):return bool(d['admit'] and s*d['value'][0]>2*d['value'][1])
    def signals(files,key,s=1):
        return all(strong(read(f)['gains'][key],s) for f in files)
    first=[k+'_native' for k in ['early','late','transfer']]
    a={}
    for k,s in [('prior-add',-1),('plasma-plus',1)]:
        a[k]=dict(both=signals(first[:2],k,s),transfer=signals(first,k,s))
    b={}
    for key in ['repeat','out']:
        t=read(key+'_native')['gains']
        b[key]={k:bool(t[k]['admit'] and (abs(t[k]['value'][0])<3 if k=='prior-shift' else t[k]['value'][0]>5)) for k in ['prior-shift','plasma-shift','pure-shift']}
    c={}
    for k in ['ref-warm2_shape','warm2-warm2_shape','ref_shape-warm2_shape']:
        c[k]=signals(['combo50','combo42'],k)
    vals=[read(k) for k in ['longa','longb']]
    q={k:average([v['scores']['gains'][k] for v in vals]) for k in ['ref-shape','ref-dual','shape-dual','shape-scalar']}
    delta={k:average([v['late_minus_early'][k] for v in vals]) for k in ['total','increment']}
    return dict(gaussian=a,displacement=b,combined=c,warmup=q,change=delta)
if __name__=='__main__':save('decisions',summary())
