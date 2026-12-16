# SPDX-License-Identifier: Apache-2.0
from local import run_local
from geometry import run
from data import *
from safety import screen
import sys


def report(k,folder):
    base,R,z=fresh(k,folder)
    kin=np.load(folder+'/'+k+'_kin.npz')['kin']
    l,e,F,M,K=R[-1]
    local=(l,base[:,:,1]+z[:,:,-1,2]+kin[:,:,1],0*F+F,0*M,K)
    out={}
    for name,t in [('original',R[-1]),('laplacian',local)]:
        y=evaluate(t,reciprocal(40))
        old=evaluate(t,spectral)
        m=stats(y)
        b=stats(base)
        loo=b[2]-m[2]
        out[name]=dict(vs_start=gain(m,b),vs_spectral=gain(m,stats(old)),
                       energy=m[0],se=max(blocks(m[1]),(len(y)-1)*se(m[2])),
                       base=b[0],base_se=blocks(b[1]),ess=m[3],peak=m[5],
                       loo=[loo.min(),loo.max()],rhat=rhat(m[1]-b[1]),
                       split=[gain(stats(y[sl]),stats(base[sl])) for sl in
                              [np.s_[::2],np.s_[1::2],np.s_[:,:40],np.s_[:,40:]]])
    print(folder,out,flush=True)
    return out


if __name__=='__main__':
    k=targets[0]
    run(k,'repeat')
    if '--hessian' in sys.argv:run_local(k,'repeat')
    save('plain40.json',dict(repeat=report(k,'repeat'),previous=report(k,'draws'),
                            stress=screen(k,'repeat'),sampling=fresh_report(k,'repeat')))
