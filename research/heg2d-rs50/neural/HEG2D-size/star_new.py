# SPDX-License-Identifier: Apache-2.0
"""Transport 30 to prospective targets by a zero-mean integration by parts."""
from star_stein import *
def paths():
    return [('s22',13,0,22),('t22',13,1,22),('s42',13,0,42),('t19',19,1,22)]
def forecast_new(build=False):
    data={}
    for j,(key,n,tri,r) in enumerate(paths()):
        d=plan(n,tri,r,1791600+100*j)
        if n==13:
            name=key[0]+'30'
            suffix='to'+str(r)
            if build:
                bridge(name,r,suffix)
                generate_stein(name,r,suffix)
            d['transport']=forecasts(name,r,suffix)
            d['stein']=score_stein(name,suffix)
        data[key]=d
    return data
if __name__=='__main__':save(root/'third.json',forecast_new(True))
