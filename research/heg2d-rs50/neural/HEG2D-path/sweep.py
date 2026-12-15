# SPDX-License-Identifier: Apache-2.0
from evolve import *
if __name__=='__main__':
    with ProcessPoolExecutor(7) as pool:
        for n in [3,4,6,8,10]:
            for b in [1.,1.5,2.,2.5]:
                tune(pool,plan([b],[n*1.5],n,True),8,.001)
        for ts in [[0,4.5],[0,9],[3,3],[0,6],[-1,6],[4,0]]:
            tune(pool,plan([.85,1.65],ts,max(3,int(np.ceil(sum(map(abs,ts))/1.5))),True),8,.001)
