# SPDX-License-Identifier: Apache-2.0
"""Supplementary compression tests for retrospective input changes."""
from degree import diffs
from extend import cells,model
from kernel35 import *
import pressure

if __name__=='__main__':
    pressure.params=build_model
    pressure.new=[]
    matched={k:pressure.test_pressure(k) for k in new}
    pressure.params=lambda k:dict(np.load(model(k)))
    pressure.raw_data=lambda k:raw_data(k,'repeat')
    save('extra_pressure.json',dict(matched=matched,
         degree={k:pressure.test_pressure(k,diffs) for k in cells}))
