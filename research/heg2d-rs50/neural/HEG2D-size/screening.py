# SPDX-License-Identifier: Apache-2.0
from gradient_rule import *
def predict(k):
    n,r,u,L=box(k)
    q,O=modes(k)
    S,h,M,P,Q=cm.fields_q(q,r,O)
    f=lambda x:1+(-.75+4*x)/(1+16*x*x)
    w=1e6/n*(q/r)**2
    out={}
    for key,v in [('bare',0.),('lead',.25),('full',f(h)),('one',f(S*h)),('two',f(S*S*h)),('vertex',.25+(f(h)-.25)*S),('square',.25+(f(h)-.25)*S*S),('exchange',f(h*(S/O)**2))]:
        out[key]=cm.harmonic(S,h,P+Q*v,0)@w
    return out
if __name__=='__main__':
    for r in [5,10,12,14,15,20,25,30,35,40,50]:
        d=predict(f'29_P_29_0_{r}')
        print(r,np.round([150*(10/r)**(4/3)]+[v[2] for v in d.values()],2))
