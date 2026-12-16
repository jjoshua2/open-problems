# SPDX-License-Identifier: Apache-2.0
"""Learn a sampling proposal for the longer map. Never modify the target."""
from refine_long import *
def tilt(x):
    a=2*features(x,L,r)[0][:,ids]@long
    y=x.copy()
    for _ in range(16):
        D,H=fields(y,np.zeros((len(y),52)),1.)[2:4]
        sg,l=np.linalg.slogdet(np.eye(52)+H/8)
        assert (sg>0).all()
        a+=.5*l
        y+=D.reshape(x.shape)/8
    return a
def charges(x):
    return delta_fn(dict(enumerate(np.eye(8))),np.zeros(8))(x,k)[0]
def plan():
    out={}
    for label,t in [('train',load()),('repeat',second())]:
        x=positions(t['rows'].reshape(-1,106),26)[0]
        F=charges(x)
        a=np.concatenate([tilt(x[i:i+32]) for i in range(0,len(x),32)])
        if label=='train':
            co=np.linalg.lstsq(F-F.mean(0),a-a.mean(),rcond=None)[0]
            out['co']=co
        v=F@co
        # Reweight an expectation from baseline to trial proposal to estimate ESS.
        # This ratio uses the old sample and can miss unvisited regions.
        def logmean(z):return np.log(np.mean(np.exp(z-z.mean())))+z.mean()
        def fraction(t):return np.exp(2*logmean(2*a)-logmean(2*t)-logmean(4*a-2*t))
        out[label]=dict(r2=1-np.var(a-v)/np.var(a),before=fraction(v*0),after=fraction(v))
        print(label,co,out[label],flush=True)
    return out
if __name__=='__main__':save(root/'proposal.json',plan())
