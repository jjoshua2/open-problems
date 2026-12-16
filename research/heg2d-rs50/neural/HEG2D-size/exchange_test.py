# SPDX-License-Identifier: Apache-2.0
"""Post-result ablation of ideal exchange in the oscillator correction."""
import numpy as np
from gradient_rule import modes,cm
from base import box,save
from replay import read
import wave_score as ws
def calculate(k,rs=None):
    n,r,u,L=box(k)
    if rs is not None:r=rs
    q,O=modes(k)
    S,h,M,P,Q=cm.fields_q(q,r,O)
    f=1+(-.75+4*h)/(1+16*h*h)
    w=1e6/n*(q/r)**2
    def price(v):return cm.harmonic(S,h,P+Q*(.25+(f-.25)*v),0)@w
    return {key:price(t) for key,t in dict(lead=0,full=1,screen=S,ratio=S/O,
        subtract=(S**-1-O**-1+1)**-1).items()}
def observations():
    old=read('../HEG2D-mixed/holdouts')['size']['cells']
    for k,d in old.items():yield 'prior/'+k,k,d['actual']['interaction']
    for k,d in read('../HEG2D-mixed/new').items():yield 'priorNew/'+k,k,d['interaction']
    for k,d in read('../HEG2D-tangent/audit').items():
        if not d['flags']:yield 'tangent/'+k,k,d['obs']['interaction']['value']
    for name in ws.allnames:
        d=read('wave_results/'+name)
        k=d['cell']
        if name in ws.dev:
            if name=='test12':a=read('changes12')
            elif name in read('cost_changes'):a=read('cost_changes')[name]
            else:continue
        else:a=d['costs']
        if a['normal']['ok']:yield 'normalized/'+name,k,a['normal']['interaction']['value']
def compare():
    out={}
    for name,k,val in observations():
        r=box(k)[1]
        d=calculate(k)
        vals={j:x[2] for j,x in d.items()}
        vals['empirical']=150*(10/r)**(4/3)
        out[name]=dict(k=k,I=val,pred=vals)
        print(name,r,np.round([*val,*vals.values()],2))
    return out
if __name__=='__main__':save('exchange_results.json',compare())
