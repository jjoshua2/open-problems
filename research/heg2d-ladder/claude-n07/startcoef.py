# python3 startcoef.py RS P OUT.npz : coefficient file of the packaged state at layer strength P, the start of a refit
import sys, numpy as np, eg
g=eg.load(float(sys.argv[1])); g.layer(float(sys.argv[2])); np.savez(sys.argv[3],c=g.coef(),eta=np.array([g.q['eta_par'],g.q['eta_anti']]))
