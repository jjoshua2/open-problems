# SPDX-License-Identifier: Apache-2.0
"""Exploratory motion-amplitude interaction. Use only previously saved series."""
from pathscan import case,cap_row,densities,stats,save,evaluate,spectral
from report import blocks,se
import numpy as np

def contrasts(ms):
    def difference(c):
        e,z,j=[sum(v*m[i] for v,m in zip(c,ms)) for i in (0,1,2)]
        return [e,max(blocks(z),(len(j)-1)*se(j))]
    return dict(map=difference([1,-1,0,0]),amplitude=difference([1,0,-1,0]),
                both=difference([1,0,0,-1]),interaction=difference([-1,1,1,-1]),
                ess=[m[3] for m in ms],peak_chain=[m[5] for m in ms])
def run(label):
    def trial(d,a):
        _,r,b=case(label,2*d-1) if label!='cap' else cap_row(2*d-1)
        return stats(evaluate(tuple(v[len(b)//2:] for v in r),a/d*spectral))
    m=contrasts([trial(1,1),trial(2,1),trial(1,2),trial(2,2)])
    print(label,np.round([m[k] for k in ['map','amplitude','both','interaction']],2).tolist(),round(min(m['ess']),3),round(max(m['peak_chain']),3))
    return m
if __name__=='__main__':
    save('coupling.json',{k:run(k) for k in ['cap']+[f'n{rs}_{s}' for rs in densities for s in [0.,.25,.5,.75,1.]]})
