# SPDX-License-Identifier: Apache-2.0
"""One 29-electron extrapolation. Use a zero-padded radius for legacy two-digit keys."""
import sys,numpy as np
from pathlib import Path
from base import box,save
import wave_forecast as wf, wave_width as ww, wave_score as ws, wave_bank as wb, mode_bank as mb
from replay import read
name='test08'
k='29_P_29_0_08'
def activate():
    # Only bypass portable's two-digit radius restriction for this specific instance.
    original=wf.portable.generate
    def small(n,r,pol):
        if (n,r,pol)!=(29,8,True):return original(n,r,pol)
        inst=original(n,10,True)[0]
        inst['params']['rs']=8
        inst['instance_id']='HEG2D/square_'+k
        p=wf.portable.transfer_half(k)
        assert p['cutoff']<=box(k)[3]/2+1.e-10
        return inst,p
    wf.portable.generate=small
    wf.keys={name:k}
    mb.cases[name]=(wf.folder,k)
    ws.converted.add(name)
def forecast():
    out=wf.forecast(name)
    def model(r,tag):
        return ww.price(k,r,tag if tag!='variable' else r)
    eps=.0001
    out['widths']={str(j):[model(8,j),np.log(model(8*np.exp(-eps),j)/model(8*np.exp(eps),j))/(2*eps)]
                   for j in ['variable','quadrature','geometric',20,30]}
    return out
def report():
    with wb.convention():
        d=ws.score(name)
    a=d['costs']['tangent']['alpha'][-1]
    i=d['direct']['interaction']
    f=read('predicted08')['widths']['quadrature']
    ok=not d['direct']['flags'] and d['costs']['normal']['ok']
    d['width_tests']=dict(I=i,alpha=a,forecast=f,
        results=['reject' if not ok else ('pass' if abs(v[0]-w)<=t else 'miss')
                 for v,w,t in zip([i,a],f,[3.,.1])])
    print(d['width_tests'],d['tests'],d['direct']['flags'])
    return d
if __name__=='__main__':
    activate()
    cmd=sys.argv[1]
    if cmd=='setup':
        inst,p,_=wf.trial(k)
        save('instances/'+k+'.json',inst)
        np.savez(wf.file(k),**p)
        d=forecast()
        print(d['widths'],d['power'],d['gain'])
        save('predicted08.json',d)
    elif cmd=='sample':
        import holdout
        holdout.rare40=k
        holdout.long_run()
        holdout.sample(k,1780400,wf.folder,wf.file(k))
    elif cmd=='bank':wb.calculate(name)
    elif cmd=='report':save('wave_results/'+name+'.json',report())
    elif cmd=='check':
        import wave_check
        wave_check.run(name)
    else:raise ValueError(cmd)
