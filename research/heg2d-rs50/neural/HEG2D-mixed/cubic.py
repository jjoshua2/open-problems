# SPDX-License-Identifier: Apache-2.0
"""No fitted coefficients. Only steps 1,2,3 and the baseline enter the forecast."""
from data import *
from geometry import batch,run
from imbalance import k as imbalance
import time,sys


def predict(base,rs,d):
    a,b,c=rs
    t=8*d
    def cubic(u,v,w):
        return t*u+t*(t-1)/2*(v-2*u)+t*(t-1)*(t-2)/6*(w-3*v+3*u)
    e=base[:,:,1]
    K=a[4]+(t-1)*(b[4]-a[4])+(t-1)*(t-2)/2*(c[4]-2*b[4]+a[4])
    return cubic(a[0],b[0],c[0]),e+cubic(a[1]-e,b[1]-e,c[1]-e),a[2],cubic(a[3],b[3],c[3]),K


def early_rows(k):
    raw=np.load('draws/'+k+'.npz')['rows']
    flat=raw.reshape(-1,raw.shape[-1])
    z=np.vstack([batch(k,flat[j:j+32],early=True) for j in range(0,len(flat),32)]).reshape(*raw.shape[:2],3,-1)
    base=np.stack([raw[:,:,0]*0,raw[:,:,0]],-1)
    return [predict(base,[select(row(z[:,:,j])) for j in range(3)],d) for d in [.5,1.]]


def compare(k):
    t=time.process_time()
    rows=early_rows(k)
    pred=corners(rows)
    out={'forecast':details(pred),'pilot':details([a[:12] for a in pred])}
    print(k,'early CPU',time.process_time()-t,[out['forecast'][j] for j in keys],flush=True)
    if k==imbalance:
        save('spin_forecast.json',out)
        run(k)
    actual=corners(fresh(k)[1][2:])
    out.update(actual=details(actual),validation=details([a[12:] for a in actual]))
    res=contrasts([tuple(u-v for u,v in zip(stats(a),stats(b))) for a,b in zip(pred,actual)])
    out['residual']={j:res[j] for j in keys}
    print(k,'residual',np.round(list(out['residual'].values()),3),flush=True)
    return out


if __name__=='__main__':
    save('cubic.json',{k:compare(k) for k in [imbalance]+targets})
    from safety import screen,validate
    save('spin.json',dict(sampling=fresh_report(imbalance),stress=screen(imbalance)))
    validate(imbalance)
