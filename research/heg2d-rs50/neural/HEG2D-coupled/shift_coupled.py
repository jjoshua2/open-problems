# SPDX-License-Identifier: Apache-2.0
from eval_coupled import *
from scipy.special import logsumexp
def estimate():
    d=config('compressed')
    p=np.array(d['p'])
    a=np.array(d['pars']['motion']['a'])
    ratios=[]
    for s in train:
        x,u,*rest=get(s)
        l=rest[-1]
        logs=[]
        for i in range(0,len(x),100):
            t=x[i:i+100]
            v=u[i:i+100]
            U,g,h,_=fields(t,v)
            F,_=amplitudes(U,g,h)
            F[:,:M]-=2*np.pi-13.
            val=2*(F@a)
            for j in range(3):
                r,H,_=stepkernel(t,v,p/3)
                val+=np.linalg.slogdet(np.eye(52)+H)[1]
                t=t+r.reshape(t.shape)
            logs.append(val)
        ratios.append(float(logsumexp(l+np.concatenate(logs))-logsumexp(l)))
    print(ratios,np.mean(ratios))
    (here/'shift.json').write_text(json.dumps(ratios))
if __name__=='__main__':estimate()
