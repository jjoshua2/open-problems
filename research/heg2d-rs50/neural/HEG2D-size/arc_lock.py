# SPDX-License-Identifier: Apache-2.0
"""Freeze the duration series and analytic sampling proposal."""
from arc_guide import *
from arc_fit import square
def model(j,tag):
    b=vec(j)
    if tag=='old':return b
    if tag=='simple':
        b[:4]=square(1.,2/3,4.)*j/8
        b[4:10]=j/20*np.array([4.5,-2.,1.,-.6,-.2,0])
        return b
    d=json.loads((root/'positive.json').read_text())
    if tag=='line':return np.array(d['20']['b'])*j/20.
    if tag=='fit':return np.array(d[str(j)]['b'])
    if tag=='spectral':
        b[:4]=model(j,'fit')[:4]
    elif tag=='pair':
        b[4:]=model(j,'fit')[4:]
    else:raise ValueError(tag)
    return b
steps=[16,20,24,28]
def plan():
    proposal=versions(26,50,long)['center']*2.5
    pred={}
    for j in steps:
        t=bank('tilt',j)
        u=t[1][:,-8:]*26
        x=u@prev.coef()
        h=u@proposal
        pred[j]={}
        for key in ['old','fit','line','simple','spectral','pair']:
            b=model(j,key)
            a=cost(*t,b)[:,:,0].ravel()/2+x
            pred[j][key]=dict(b=b,ess=frac(x,a,h))
    return dict(proposal=proposal,pred=pred)
if __name__=='__main__':save(root/'fresh_lock.json',plan())
