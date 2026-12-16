# SPDX-License-Identifier: Apache-2.0
"""Fixed training rule and target-independent transfer of log amplitudes."""
from adjust_fit import *
training=['fresh','balance']
legacy=['far','metric','tri42','dense']
draws={'new50':(False,50,1792500),'new50b':(False,50,1792600),
       'new46':(False,46,1792700),'newtri':(True,50,1792800)}
cases=training+legacy+list(draws)
def meanF(a):
    return weights(a[0][:,:,0].ravel())@a[1]
def source():
    t=combine(*(get(k) for k in training))
    mu=np.mean([meanF(bank(k)) for k in training],0)
    np.savez_compressed(root/'source.npz',mu=mu,**{k:t[k] for k in ['d','K','djk']})
def train():
    t=dict(np.load(root/'source.npz'))
    a=scan(t)
    assert abs(t['d'][:width]@duplicate(False,50)-t['d'][width])<1.e-7
    data,_=old(t)
    v=versions(t)
    return dict(draws=draws,order=labels,rank=a['rank'],blocks={k:{j:b[j] for j in ['rank','noise','gain']} for k,b in data.items()},
      screen={key:{j:a[j][i] for j in ['fraction','k','d','se']} for i,key in enumerate(new)},
      arms={key:dict(b=b,offset=t['mu']@b,forecast=price(t,b)) for key,b in v.items()})
def adapt(b,tri,r):
    b=np.array(b).copy()
    if tri:
        grid=np.sqrt([1,2,4,5,8,9,10,13,16])
        s=np.sqrt(np.unique(cell26.geometry(True)[-1].round(10)))
        for i in [74,82]:
            b[i:i+8]=np.pad(np.interp(s,grid,np.r_[b[i:i+8],0.]),(0,8-len(s)))
    # Native spectral prefactors and squared displacement already scale with density.
    b[np.r_[0:64,68:90,91:102,103:n]]*=np.sqrt(r/50)
    return b
def cap(u):
    t=1+u**4
    return u*t**(-.25),t**(-1.25)
if __name__=='__main__':
    source()
    save(root/'plan.json',train())
