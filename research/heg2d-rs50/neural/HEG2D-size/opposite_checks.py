# SPDX-License-Identifier: Apache-2.0
"""Apply the inherited pressure tests also to the opposite compensation convention."""
import challenge,corner_change as cc,mode_bank as mb,pressure,size_checks
from base import save
import jax
def opposite(name):
    folder,k=mb.cases[name]
    _,p,x=(mb.crossed.load if name in mb.crossed.cases else mb.check_action.load)(name)
    p['p']=p['p']+mb.norm_change(name)
    old=pressure.params,pressure.raw_data,pressure.new,pressure.build
    try:
        pressure.params=lambda key:p
        pressure.raw_data=lambda key:dict(rows=x)
        pressure.new=[]
        pressure.build=size_checks.build_base
        return dict(stress=pressure.test_pressure(k))
    finally:
        pressure.params,pressure.raw_data,pressure.new,pressure.build=old
        jax.clear_caches()
if __name__=='__main__':
    out={name:opposite(name) for name in cc.names}
    challenge.activate()
    out[challenge.name]=opposite(challenge.name)
    save('opposite_checks.json',out)
