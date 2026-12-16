# SPDX-License-Identifier: Apache-2.0
"""Generate target states and numerical forecasts before sampling 25."""
import portable, size_rule as sr, liquid, shell_law, mode_bank as mb
from base import *
import sys
tests={'test29':'29_P_29_0_25','test37':'37_P_37_0_25'}
folder='forecast25'
for name,k in tests.items():mb.cases[name]=(folder,k)

def file(k):return Path(folder,k+'_model.npz')

def trial(k):
    n,r,up,L=box(k)
    assert up==n
    inst,p=portable.generate(n,r,True)
    m=26
    src=sr.source(sr.cells[1])
    a=m*np.pad(sr.load_source(sr.cells[1])['p'],(0,4))
    pure=sr.rpa_charge(k[:-2]+'30')*np.interp(sr.wave(n),sr.wave(m),a/sr.rpa_charge(src))*np.sqrt(r/30)/n
    old=p['p']
    p['p']=.5*(old+pure)
    return inst,p,p['p']-old

def forecast(k,p,b):
    d=shell_law.shell(k,b)
    rpa=d['rpa']
    dw=liquid.conditional(k,p,b)[0][-1]
    a=rpa['dlam']
    return dict(shells=d,width=dw,shift=a,absolute=a,interaction=dw+rpa['mixed'],
                long_only=rpa['mixed'],gain_vs_third=rpa['K']*(a-1/3)**2,
                original_I=150*(10/box(k)[1])**(4/3))
def setup():
    Path(folder).mkdir(exist_ok=True)
    out={}
    for name,k in tests.items():
        inst,p,b=trial(k)
        save('instances/'+k+'.json',inst)
        np.savez(file(k),**p)
        out[name]=forecast(k,p,b)
        print(name,{j:round(v,4) for j,v in out[name].items() if j!='shells'})
    save('predicted25.json',out)

def sample(name):
    from draw_size import sample as draw
    import holdout
    k=tests[name]
    holdout.rare40=k
    holdout.long_run()
    draw(k,1770100+100*list(tests).index(name),folder,file(k))

if __name__=='__main__':
    arg=sys.argv[1]
    if arg=='setup':setup()
    elif arg in tests:sample(arg)
    elif arg=='bank':
        import size_eval
        for name,k in tests.items():
            size_eval.run(k,folder,file(k))
            mb.make(name)
