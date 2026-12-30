#!/usr/bin/env python3
"""Exact arithmetic check of the externally credited Physics Commons review.

Does not prove the Hamiltonian inequalities; the analytic derivation is in the
review and companion README. No approximate floating-point values are used.
"""
from fractions import Fraction as F
from math import factorial

def atan_partial(x, n):
    return sum(((-1)**k*x**(2*k+1)/F(2*k+1) for k in range(n+1)), F())

def main():
    g, lam = F(3,2), F(7,20)
    x = lam**2*g**2
    assert x == F(441,1600)
    phonon_gain = g*g*(1+2*lam-lam*lam)/4
    assert phonon_gain == F(5679,6400)
    # Alternating decreasing series: odd degree is a lower bound.
    exp_lower = sum(((-x)**k/F(factorial(k)) for k in range(10)), F())
    # Machin identity pi=16atan(1/5)-4atan(1/239).
    # Even final n gives overestimate, odd gives underestimate.
    pi_upper = 16*atan_partial(F(1,5),10)-4*atan_partial(F(1,239),3)
    assert pi_upper > 0 and exp_lower > 0
    # sin(pi/L) <= pi/L, all even L>=4 have closed-shell free hopping.
    hopping_gain = 2*exp_lower/pi_upper
    gain_lower = phonon_gain + hopping_gain
    assert gain_lower > F(13706,10000)
    # Completing the square gives separable floor -97/72.
    assert F(9,8)*F(4,9)**2+F(9,8) == F(97,72)
    gap_lower = gain_lower - F(97,72)
    assert gap_lower > F(23,1000)
    print("PASS: E0/L <= -13706/10000; (E_sep-E0)/L >= 23/1000, t=1.")
    print("All checks exact rational; external analytic proof credited.")

if __name__ == "__main__":
    main()
