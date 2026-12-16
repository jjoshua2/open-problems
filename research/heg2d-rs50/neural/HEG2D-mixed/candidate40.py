# SPDX-License-Identifier: Apache-2.0
"""Research adapter for the fixed 21/40 rule. Use JAX x64 and models/21_P_21_0_40/params.npz."""
from state import adapter,wrap
from response import reciprocal


def build(instance):
    p=instance['params']
    if (p['N_up'],p['N_dn'],p['rs'])!=(21,0,40):
        raise ValueError('requires 21 polarized electrons at rs=40')
    return wrap(instance,adapter(True).build(instance),reciprocal(40))
