"""Apply only to the matched unpolarized 2D transfer parent. For other parents refit first."""
import numpy as np
def predict(rs):
    return -1.785672693291896-2*np.sqrt(30)*.16697332820077967*(np.sqrt(rs)-np.sqrt(30))
def apply(parameters,rs):
    from stiffness.spin_patch import patch
    return patch(parameters,rs,predict(rs))
