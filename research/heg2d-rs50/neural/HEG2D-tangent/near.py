# SPDX-License-Identifier: Apache-2.0
"""Use the original prediction machinery with the new input shift."""
import forecast_new as fw
from kernel35 import *

def predict(k,source):
    # Isolate the unchanged Hamiltonian and weights. Only the old 15 draw is used.
    prev=fw.shift
    try:
        fw.shift=delta
        return fw.generate(k,source)
    finally:
        fw.shift=prev

if __name__=='__main__':
    source='--direct' not in sys.argv
    save(('forecasts' if source else 'observations')+'23.json',{k:predict(k,source) for k in near})
