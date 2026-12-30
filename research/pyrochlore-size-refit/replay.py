"""Repeat every held-out fixture using two off-node points for linear columns.
Keep the nonlinear parent on its submitted formula and preserve the first audit.
"""
from check import evaluate
from sample import load
import numpy as np,json,time

def stable_columns(z,i,j,g,x,line):
    sign,log,raw,d=evaluate(z,i,j,g,x)
    f=z['f']
    up,dn=np.where(x>0)[0],np.where(x<0)[0]
    inv=np.linalg.inv(f[up][:,dn])
    k=np.argsort(abs(inv).ravel())[-1-line]
    a,b=np.unravel_index(k,inv.shape)
    lo,hi=dn[a],up[b]
    dist=max(.004,3./abs(inv[a,b]))
    v=np.zeros_like(raw)
    for shift in [dist,-dist]:
        t=f.copy()
        t[np.ix_([lo,hi],[lo,hi])]+=shift
        sig,lg,col,_=evaluate(dict(z,f=t),i,j,g,x)
        v+=.5*sig*sign*np.exp(lg-log)*col
    v[0]=raw[0]
    return sign,log,v,d

def replay(n,key,fixtures,line):
    z,i,j,g,_=load(n)
    w=np.array(json.load(open(f'fit{n}.json'))['coefficients']['extended'])
    pack=np.load(key+'.npz')
    rows=pack['xy'].reshape(-1,52)
    xs=pack['xs'].reshape(-1,n)
    e=np.array(rows[:,:25]@w)
    y=np.array(rows[:,25:50]@w)
    E=e@y/(e@e)
    checks={a['row'] for a in fixtures}
    checks.add(int(np.argmax(abs(e*(y-E*e)))))
    checks.add(int(np.argmax(abs(y-E*e))))
    report=[]
    for k in sorted(checks):
        x=xs[k]
        sign,log,b,d=stable_columns(z,i,j,g,x,line)
        act=b*d
        for a,c in zip(i,j):
            if x[a]==x[c]:continue
            swap=x.copy()
            swap[a]*=-1
            swap[c]*=-1
            s,l,v,_=stable_columns(z,i,j,g,swap,line)
            act+=.5*s*sign*np.exp(l-log)*v
        ref=np.r_[b,act]/rows[k,-1]
        diff=abs(rows[k,:50]-ref)/(1+abs(ref))
        report.append(dict(k=k,spin=''.join('+' if a>0 else '-' for a in x),
                           R=rows[k,50],basis=diff[:25].max(),action=diff[25:].max(),
                           parent=max(diff[0],diff[25]),X=b@w/rows[k,-1],Y=act@w/rows[k,-1],
                           errTrialX=abs(b@w/rows[k,-1]-e[k]),errTrialY=abs(act@w/rows[k,-1]-y[k])))
    return report
if __name__=='__main__':
    data=json.load(open('checks-test1-.json'))
    start=time.process_time()
    out={}
    for key,fs in data.items():
        if key=='cpu':continue
        n=int(key.split('-')[1])
        for line in range(2):
            ref=replay(n,key,fs,line)
            out[key+'-'+str(line)]=ref
            print(key,line,*[max(r[k] for r in ref) for k in ['basis','action','parent','errTrialX','errTrialY']],flush=True)
    out['cpu']=time.process_time()-start
    json.dump(out,open('replay.json','w'),indent=1)
    assert max(max(a['action'],a['basis']) for k,v in out.items() if k!='cpu' for a in v)<1.e-5
