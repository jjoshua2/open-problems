"""Compare stripe cost and frozen steps on the exact same weighted rows."""
import csv,sys
import numpy as np
from analyze import vectors,save,paired
from joint import kernel,cost,local,contrast,STATES
from step_curve import basis
from pack_inverse import BETA,GAMMA

STRIPES={**STATES,'three':{0:1.,1:np.sqrt(2.),2:1.}}
def read(ly,repeat=False):
    tag="rep" if repeat else "bridge"
    parts=[]
    for i in range(4):
        with np.load(f'{tag}{ly}_part{i}.npz') as f:
            assert int(f['stride'])==4 and int(f['seed'])==(68777 if repeat else {16:68261,32:68267}[ly])
            if i==0:
                print(ly,'accept',f['accept'][-80:].mean(),'max drift',f['diag'][:,-1].max())
            parts.append([f[k] for k in ['x','y','rows','m']])
    x,y,r,m=[np.concatenate(a) for a in zip(*parts)]
    assert np.all(r//4==np.arange(len(r))[:,None])
    return x,y,r,m

def weights(x):
    return 1/(1+vectors(x)[0].sum(-1,keepdims=True)**2/3)

def window(v,shifts):
    w=shifts if isinstance(shifts,dict) else dict.fromkeys(shifts,1.)
    return sum(a*np.roll(v,-j,axis=-1) for j,a in w.items())

def factor(o,shifts,b=.035,g=.010,first=False):
    v=vectors(o)[0]
    a=window(v,shifts)
    def f(z):
        r=2*(1-z)
        return 1+(b*r+g*r*r)/(1+r*r)
    if first:return window(v*f(o[...,3]),shifts)/a
    return f(window(v*o[...,3],shifts)/a)

def series(x,y,r,m,ly,shifts,coef,bal='individual'):
    k=kernel(x,y,r,m,ly,shifts,bal)
    _,e,h,_,_=k
    def mix(e):return 1+basis(e,ly)@coef
    def ratio(*args,**kw):
        return cost(k,*[factor(o,shifts,*args,**kw) for o in (x,y)])
    ans={'raw':local(k,ly,0.),'step06':local(k,ly,.06),'mixed':cost(k,mix(e),mix(h)),
         'pooled':ratio(BETA,GAMMA),'ratio':ratio(),'first':ratio(first=True)}
    return {s:v*weights(x) for s,v in ans.items()}

def compute(ly,case="bridge"):
    data=read(ly,case=="rep")
    if case=="pool":data=tuple(np.concatenate(pair,1) for pair in zip(data,read(ly,True)))
    with open('step_coeff.csv') as f:
        coef=np.array([float(t['increment']) for t in csv.DictReader(f) if t['fit']=='mixed'])
    assert len(coef)==8
    out=[]
    for mode in ['individual','mixture']:
        allstates={s:series(*data,ly,shifts,coef,mode) for s,shifts in STRIPES.items()}
        ref=allstates['eight' if ly==16 else 'one']['raw']
        print('state filter | vs parent PR | vs own | vs own abs cost | vs same filter triple  (millionths)')
        for s,filters in allstates.items():
            for name,a in filters.items():
                with np.errstate(invalid='ignore'):
                    q=paired(np.concatenate((ref[...,:2],a),-1))
                if name=='raw':q['max_abs_edge_share']=None
                row=dict(ly=ly,case=case,estimator=mode,stripe=s,step=name,**q)
                b=np.copy(a)
                b[...,0]+=b[...,2]-b[...,3]
                for test,z,target in [('own',filters['raw'],a),('abs',filters['raw'],b),
                                      ('vs_pooled',filters['pooled'],a),('vs_step06',filters['step06'],a),
                                      ('vs_three',allstates['three'][name],a),
                                      ('vs_eight',allstates['eight'][name],a),
                                      ('vs_one',allstates['one'][name],a)]:
                    d,se,worst=contrast((1,target),(-1,z))
                    row.update({test:d,test+'_se':se,test+'_worst':worst})
                out.append(row)
                if mode=='individual' and (s=='eight' or name=='raw'):
                    print(s,name,*[round(row[t+k]*1e6,2) for t in ('delta','own','abs','vs_three') for k in ('','_se')])
    return out
if __name__=='__main__':
    for n in map(int,sys.argv[1:] or [16,32]):
        for tag in (['bridge','rep','pool'] if n==16 else ['bridge']):
            save(f'{tag}{n}_stats.csv',compute(n,tag))
