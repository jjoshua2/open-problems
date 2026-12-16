# SPDX-License-Identifier: Apache-2.0
"""Two hypotheses selected on eight earlier square-cell runs."""
from compact import simple,reference,P,Q
held=['37_P_37_0_10','37_P_37_0_20','42_P_21_21_10','42_P_21_21_20']
def multipliers(rs,zeta,spin=False):
    if not spin:
        p=1+rs/20
        return p,1/p
    p=1+rs/(15+5*zeta**2)
    return p,p**(zeta**2-2)
def terms(label):
    n,_,u,d,r=label.split('_')
    def pair(spin):
        p,q=multipliers(float(r),(int(u)-int(d))/int(n),spin)
        return p*P+q*Q
    return dict(reference=reference,spectral=simple,reciprocal=pair(False),spin=pair(True))
