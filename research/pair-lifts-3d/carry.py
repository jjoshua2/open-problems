"""Start for another density: python carry.py own.npz with_lifts.npz out.npz.  Everything from the cell's own state, the lifts from the other one (they hardly depend on density)"""
import sys, numpy as np, fn3
P, x = fn3.load(sys.argv[1], "x"); Q = fn3.load(sys.argv[2]); P["orb"] = 0 * P["orb"]; P["lift"] = Q["lift"]; np.savez(sys.argv[3], x=x, **P)
