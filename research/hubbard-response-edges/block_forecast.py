"""Post-hoc error model. Hold out an entire lattice size, including all couplings."""
import numpy as np
from block_check import read
from collections import defaultdict
from analyze import save

def inputs(t):
    N=float(t['sites'])
    var=float(t['res3'])**2/N
    u=float(t['U'])
    decrease=max(0,(float(t['E2'])-float(t['E3']))/N)
    # The second model also sees the last reduction and interaction scale.
    return var,np.array([1.,np.log(max(var,1.e-18)),np.log(u),np.log1p(decrease/max(var,1.e-18))])

def run():
    rows=read('block_errors.csv')
    trials=defaultdict(list)
    for t in read('block_trials.csv'):trials[t['graph'],t['U']].append(t)
    out=[]
    def group(r):return r['graph'].split('_')[0]
    for held in sorted(set(map(group,rows))):
        X=[];Y=[]
        for r in rows:
            if group(r)==held:continue
            v=trials[r['graph'],r['U']]
            t=min(v,key=lambda a:float(a['E3']))
            var,x=inputs(t)
            if var<1.e-18 or float(r['all3'])<=1.e-12:continue
            X.append(x);Y.append(np.log(float(r['all3'])))
        for n in [2,4]:
            coef=np.linalg.lstsq(np.array(X)[:,:n],Y,rcond=None)[0]
            def prediction(t):
                var,x=inputs(t)
                if var<1.e-18:return 0.
                # The nonnegative interaction gives E(S) >= min free energy for that S.
                cap=(float(t['E3'])-float(t['free']))/float(t['sites'])
                return np.clip(np.exp(x[:n]@coef),0.,max(0.,cap))
            for r in rows:
                if group(r)!=held:continue
                v=trials[r['graph'],r['U']]
                best=min(v,key=lambda a:float(a['E3']))
                def forecast(t):
                    return prediction(t)+(float(best['E3'])-float(t['E3']))/float(t['sites'])
                rival=max(v,key=forecast)
                out.append(dict(graph=r['graph'],U=r['U'],held=held,columns=n,train=len(X),
                                error=r['all3'],winner=prediction(best),across=forecast(rival),
                                best_spin=best['S'],rival_spin=rival['S']))
    save('block_forecast.csv',out)
    for n in [2,4]:
        for name in ['winner','across']:
            a=np.array([(float(r['error']),r[name]) for r in out if r['columns']==n])
            # Treat near-exact pairs below 1e-10 equally. Retain zero-residual mistakes.
            factor=np.max(np.maximum(a,1.e-10),axis=1)/np.min(np.maximum(a,1.e-10),axis=1)
            print(n,name,'factor two',sum(factor<=2),'median',np.median(factor),
                  'MAE',abs(a[:,0]-a[:,1]).mean(),'max',abs(a[:,0]-a[:,1]).max())
    for r in out:
        if r['graph']=='4x3_PP_3_-0.35' and r['U']=='6':print(r['columns'],r['winner'],r['across'],r['rival_spin'])
if __name__=='__main__':run()
