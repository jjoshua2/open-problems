# SPDX-License-Identifier: Apache-2.0
"""Rounded 16-step neural candidate selected from the exploratory length scan."""
import numpy as np
long=np.array([3/2,121/144,4/9-121/144,44/9])
def build(instance):
    from state import neural_base,wrap
    if float(instance['params']['rs'])!=50.:raise ValueError('26/50 only')
    return wrap(instance,neural_base(instance,1.),long,2.)
