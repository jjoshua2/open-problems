"""python table.py state.npz samples_per_chain seed out_T.npz [chains]     a sample of sqrt(F^2 + 0.3^2) psi and the tables of all neighbours, for shape.py"""
import sys, time, numpy as np, pair, cells, second
z = np.load(sys.argv[1]); name = str(z["name"]); L, M, b, J = cells.cell(name); c = pair.Cell(L * M, b, J, z["f"]); C = int(sys.argv[5]) if len(sys.argv) > 5 else 64; tw = np.array(z["tw"]); tw[6] = .3; nr = second.near(c, -1); t0 = time.time(); x = np.concatenate([z["x"]] * (C // len(z["x"]) + 1))[:C]
x, o, a, xs = second.run2(c, nr, x, tw, 77 + int(sys.argv[3]), 40, int(sys.argv[2]), 3, 0); X = np.ascontiguousarray(xs.reshape(-1, c.N)); T = second.table2(c, nr, X); np.savez(sys.argv[4], T=T, X=X, tw=tw, x=x); print(name, T.shape, f"{time.time()-t0:.0f} s")
