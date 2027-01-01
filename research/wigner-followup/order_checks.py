"""Diagnostic for the obstruction in ORDER.md. No extrapolation used as proof."""
import numpy as np


def factor(m, H):
    i = np.arange(m)
    x = i + H*np.sin(2*np.pi*i/m)
    assert 2*np.pi*H/m < 1 and x[0] == 0 and x[-1] < m and np.all(np.diff(x) > 0)
    # For the annulus 0.8 to 1.2 times the first reciprocal radius,
    # at least one absolute dual coordinate is in [0.45,1.4] since
    # max |k.a_j| >= a |k|/2 and the radius is a. Allowed xi are j/m.
    modes = np.arange((45*m+99)//100,14*m//10+1)
    peak = 0.
    for j in range(0,len(modes),64):
        phase = np.outer(modes[j:j+64]/m,x)
        peak = max(peak,np.max(np.abs(np.exp(2j*np.pi*phase).mean(axis=1))**2))
    # The allowed pair attaining the full-shell max need not attain this bound.
    return peak


print("m  H^2/m  ideal  deformed_one_factor_max_squared")
for m in (128,256,512,1024,2048,4096):
    H = m**.25
    ideal = factor(m,0)
    distorted = factor(m,H)
    assert abs(ideal-1)<1.e-12 and 0<distorted<.1
    print(m, "%.7f  %.7f  %.7f"%(H*H/m,ideal,distorted))
