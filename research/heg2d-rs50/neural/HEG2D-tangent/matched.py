# SPDX-License-Identifier: Apache-2.0
"""Retrospective same-target comparison. Reuse nearest compact samples."""
from kernel35 import *
from audit import diag,terms
from data import archived,evaluate
import forecast_new as fw
import bridge

def run(k):
    r=dims(k)[1]
    src=k[:-2]+('23' if r==25 else '35')
    raw=raw_data(src)['rows']
    flat=raw.reshape(-1,raw.shape[-1]).copy()
    scale=dims(src)[1]/15
    flat[:,0]=(flat[:,0]-1e6*flat[:,1])*scale**2+1e6*flat[:,1]*scale
    flat[:,1]*=scale
    prev=fw.shift
    try:
        fw.shift=lambda x,key:delta(x,key,src)
        z=np.vstack([fw.batch(k,flat[i:i+32],True) for i in range(0,len(flat),32)])
    finally:
        fw.shift=prev
    z=z.reshape(*raw.shape[:2],8,2).transpose(2,0,1,3)
    np.savez_compressed('matched/'+k+'.npz',z=z)
    return evaluate_case(k,z)

def evaluate_case(k,z):
    r=dims(k)[1]
    d=fw.report(z)
    first=np.load('observations/'+k+'.npz')['z']
    def diff(a,b):
        m,s=contrast([a],[1])
        n,t=contrast([b],[1])
        return [m-n,np.hypot(s,t)]
    d['original_minus_compact']={j:diff(first[i],z[i]) for i,j in [(0,'base'),(5,'rec'),(7,'rec_fix')]}
    d['diagnostics']={j:diag(z,c) for j,c in dict(terms,rec={5:1},rec_fix={7:1}).items()}
    if r==30:
        a,rows=archived(k)
        y=evaluate(rows[-1],reciprocal(30))
        d['compact_minus_fitted']=dict(base=diff(z[0],a),rec=diff(z[5],y),rec_fix_vs_base=diff(z[7],a))
        d['fitted']={j:dict(value=contrast([v],[1]),ess=stats(v)[3],peak=stats(v)[5]) for j,v in [('base',a),('rec',y)]}
    print(k,d['original_minus_compact'],d.get('compact_minus_fitted'),min(v['ess'] for v in d['arms'].values()),
          max(v['rhat'] for v in d['diagnostics'].values()),max(max(v['split_z']) for v in d['diagnostics'].values()),flush=True)
    return d

if __name__=='__main__':
    Path('matched').mkdir(exist_ok=True)
    save('matched.json',{k:run(k) for k in new})
