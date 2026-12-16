# SPDX-License-Identifier: Apache-2.0
"""Forecast the 35 energy from positions sampled at 23 on the same transfer path."""
import forecast_new as fw
from kernel35 import *

def forecast(k):
    src=k[:-2]+'23'
    a=raw_data(src)['rows']
    f=a.reshape(-1,a.shape[-1]).copy()
    # batch(source=True) expects energy units in a 15 box. Restore those units
    # keeping the sampled fractional log derivative and positions unchanged.
    scale=23/15
    f[:,0]=(f[:,0]-1e6*f[:,1])*scale**2+1e6*f[:,1]*scale
    f[:,1]*=scale
    prev=fw.shift
    try:
        fw.shift=lambda x,key:delta(x,key,src)
        z=np.vstack([fw.batch(k,f[i:i+32],True) for i in range(0,len(f),32)])
    finally:
        fw.shift=prev
    z=z.reshape(*a.shape[:2],8,2).transpose(2,0,1,3)
    np.savez_compressed('via23/'+k+'.npz',z=z)
    d=fw.report(z)
    print(k, [d[j] for j in ['map','amplitude','interaction','both']],d['reciprocal']['gain'],
          min(v['ess'] for v in d['arms'].values()))
    return d

if __name__=='__main__':
    if '--direct' in sys.argv:
        save('observations35.json',{k:fw.generate(k,False) for k in far})
    elif '--failed' in sys.argv:
        from near import predict
        save('forecasts35.json',{k:predict(k,True) for k in far})
    else:
        Path('via23').mkdir(exist_ok=True)
        save('via23.json',{k:forecast(k) for k in far})
