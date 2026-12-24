"""state file of a run of rfit.py on its own cell, averaged over the last quarter of the steps: rfinal.py run.npz lam lx,ly,nup out.npz"""
import sys, numpy as np, cells as J
c = J.Cell(J.Ref(int(sys.argv[2])), *map(int, sys.argv[3].split(","))); st = J.build(c, sys.argv[1]); co, c0 = J.coefs(sys.argv[1]); st.save(sys.argv[4], coef=co, c0=c0, taus=[.4], rmax=1, x=np.load(sys.argv[1])["x0"]); print("saved", c0)
