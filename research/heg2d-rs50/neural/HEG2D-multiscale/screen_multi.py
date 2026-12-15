# SPDX-License-Identifier: Apache-2.0
"""Training only. Check finite trajectories before opening any new evaluation."""
from path_multi import *
from design_multi import solve,moments
def choices():
    z=moments()
    return dict(repeat=(base,1,[1,2,3,4,5]),free=(solve(z,17,.01),3,[1,2,3,4]),
                coupled=(solve(z,17,.01,'moment'),3,[1,2,3,4]),
                static=(solve(z,17,.01,'static'),3,[1,2,3,4]),
                wide=(solve(z,38,.01,'moment'),3,[1,2,3,4]),
                spin=(solve(z,0,.08,'free',38),2,[1,2,3]))
def screen(arg):
    s,tag=arg
    theta,n,counts=choices()[tag]
    row=data(s)
    row=block(row,slice(s%5,None,5))
    r=batch(row,theta,n,counts)
    d=[stats(r[k:k+2]) for k in range(0,len(r),2)]
    return np.array(d)-np.array([stats(row[5:]+row[3:4])[0],0])
if __name__=='__main__':
    with ProcessPoolExecutor(6) as pool:
        for tag in choices():
            z=np.array(list(pool.map(screen,[(s,tag) for s in trainids])))
            print(tag,z.mean(0).round(4),z[:,:,0].round(2),flush=True)
