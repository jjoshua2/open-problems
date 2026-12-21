"""Frozen 74/30 update for shells/star74_30.npz with the original gate."""
import numpy as np
from pathlib import Path
from importlib.util import spec_from_file_location, module_from_spec
# return/shells.py can shadow the directory when older simulation modules are loaded.
_spec = spec_from_file_location("star_parent", Path(__file__).resolve().parents[1] / "shells" / "state2.py")
state2 = module_from_spec(_spec)
_spec.loader.exec_module(state2)
from stiffness.spin_patch import feature

def correction(xp, pos):
    """Add to log amplitude at true positions, scaled by rs. Do not apply transfer.py too."""
    if pos.shape != (74, 2):
        raise ValueError("This update was measured on 74/30 only")
    f = feature(xp, pos)
    radius = (2*np.pi/np.sqrt(3))**.5
    pair2 = state2.stars(xp, pos, np.sqrt(74*np.pi), radius, 3.3, 1.)[10]
    residual = pair2 - 450.1868874213945*f - 128.7547636546335
    return .4215272623447384*f - xp.arcsinh(.0006447405252608344*residual)

def make(xp=np):
    """Return a function of the unmodified star parameters and flattened Cartesian bohr."""
    parent = state2.make(74, 30, xp)
    def state(params, x):
        sign, logabs = parent(params, x)
        return sign, logabs + correction(xp, x.reshape(74, 2)/30.)
    return state
