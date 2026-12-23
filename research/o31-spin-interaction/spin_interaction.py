"""O-31: why I barely moves with polarization (charge oscillator + RPA).
Own implementation from library formulas collective-oscillator-costs and
rpa-charge-jastrow-2d (research-index). No cloned code run.
"""
import json, math
import numpy as np
from math import pi, sqrt, erfc, asin

def S0(q, z):
    tot = 0.0
    for sgn in (1, -1):
        f = (1 + sgn * z) / 2
        if f <= 0: continue
        x = q / (2 * sqrt(2 * (1 + sgn * z)))   # qF_sigma = sqrt(2(1+sgn z))
        s = 1.0 if x >= 1 else (2/pi)*(asin(x) + x*sqrt(max(0.0, 1-x*x)))
        tot += f * s
    return tot

def I_mode(v, h, F):
    E = {}
    for d in (0.5, 1.0):
        ell = (1 + h/8) ** (-16*d)
        for a in (0.5, 1.0):
            Z = 1 + ell*(v - 1 - 2*a*F)
            E[d, a] = (Z - v)**2/(4*Z)
    return E[1, .5] + E[.5, 1] - E[1, 1] - E[.5, .5]

def I_total(rs, z, h0):
    tau = 18.96989*(rs/50)**1.5
    qs = np.linspace(0.02, 8, 4000); tot = 0.0
    for q in qs:
        v = sqrt(1/S0(q, z)**2 + 8*rs/q**3)
        h = h0*math.exp(-(q/2.5)**2)
        P = -10*tau/(3*rs*q)*erfc(2*sqrt(tau)*q/rs)
        Q = -rs**2*h*h/(tau*q*q)
        F = P + Q*(0.5+4*h)**2/(1+16*h*h)
        tot += q**3 * I_mode(v, h, F)
    return 1e6/(4*rs**2)*tot*(qs[1]-qs[0])

if __name__ == "__main__":
    out = {}
    # 1) large-v cancellation: I_mode tends to a v-independent limit
    lim = []
    for v in (5, 10, 20, 40, 80):
        lim.append(I_mode(v, 0.1, -0.5))
    out["I_mode_vs_v_h0.1_F-0.5"] = lim
    # analytic limit derived in README: (ell_h-ell_1)*F/2 ... checked numerically
    ell1 = (1+0.1/8)**-16; ellh = (1+0.1/8)**-8
    out["limit_formula"] = (-0.5)*(ell1-ellh)*(1+ell1*ellh)/(4*ell1*ellh)
    # 2) zeta scan
    for rs in (10, 22, 30):
        for h0 in (0.05, 0.1, 0.2):
            vals = [I_total(rs, z, h0) for z in (0, 0.36, 0.8, 1.0)]
            out[f"rs{rs}_h{h0}"] = {"I": vals, "ratio": [v/vals[0] for v in vals]}
            print(rs, h0, [round(v,2) for v in vals], [round(v/vals[0],4) for v in vals])
    print("I_mode(v) ->", lim, "formula", out["limit_formula"])
    json.dump(out, open("results.json", "w"), indent=1)
