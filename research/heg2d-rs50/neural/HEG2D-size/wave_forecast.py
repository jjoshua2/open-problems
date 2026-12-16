# SPDX-License-Identifier: Apache-2.0
"""Two new shell sizes and one high-density discriminator. No target positions needed."""
import sys, numpy as np
from pathlib import Path
from base import box,save
import predict25 as ft, mode_bank as mb, gradient_rule as gr, screening, breadth, portable
from collective import cell
import projected as pj
keys={'test45p':'45_P_45_0_22','test50b':'50_P_25_25_22','test10p':'37_P_37_0_10'}
folder='wave_data'
for name,k in keys.items():mb.cases[name]=(folder,k)
def file(k):return Path(folder,k+'_model.npz')

def trial(k):
    n,r,up,L=box(k)
    assert breadth.bound(n)<1
    if up==n:return ft.trial(k)
    inst,p=portable.generate(n,r,False)
    src=ft.sr.source(k)
    a=26*np.pad(ft.sr.load_source(k)['p'],(0,4))
    pure=ft.sr.rpa_charge(k[:-2]+'30')*np.interp(ft.sr.wave(n),ft.sr.wave(26),a/ft.sr.rpa_charge(src))*np.sqrt(r/30)/n
    old=p['p']
    p['p']=.5*(old+pure)
    return inst,p,p['p']-old

def forecast(name):
    k=keys[name]
    n,r,up,_=box(k)
    _,_,delta=trial(k)
    g=gr.project(k)
    tag='neutral' if n==up else 'flat'
    out=screening.predict(k)
    shift=ft.shell_law.shell(k,delta)['rpa']['dlam']
    # Price doubled-to-normal changes by the frozen eight-shell model.
    q=ft.sr.wave(n)
    cm=gr.cm
    S,h,M,P,Q=cm.fields_q(q,r,ft.sr.ideal(k))
    W=1e6/n*(q/r)**2*np.array([len(v)/2 for v in cm._g_shells(1.,8)])
    A=cm.amps(h,P,Q)['spectral']
    d=(cm.harmonic(S,h,A,0)-cm.harmonic(S,h,A,-n*delta))@W
    return dict(tag=tag,lambda_star=g[tag][0],gain=g[tag][1],shape_gain=g[tag][2],projection=g,
        interaction=out['vertex'][2],power=150*(10/r)**(4/3),oscillators=out,shift=shift,cost_change=d)

def setup():
    Path(folder).mkdir(exist_ok=True)
    for name,k in keys.items():
        inst,p,_=trial(k)
        save('instances/'+k+'.json',inst)
        np.savez(file(k),**p)
    pred={name:forecast(name) for name in keys}
    save('wave_predictions.json',pred)
    for name,d in pred.items():print(name,{j:t for j,t in d.items() if not isinstance(t,dict)})
def sample(name):
    from draw_size import sample as draw
    import holdout
    k=keys[name]
    holdout.rare40=k
    holdout.long_run()
    draw(k,1780100+100*list(keys).index(name),folder,file(k))
if __name__=='__main__':
    if sys.argv[1]=='setup':setup()
    else:sample(sys.argv[1])
