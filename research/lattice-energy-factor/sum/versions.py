"""python versions.py host.npz out.npz     adds the eight operations that keep the hexagon pattern (sum/mixfit.py) to a pair state's file"""
import os, sys, numpy as np; h = os.path.dirname(os.path.abspath(__file__)); sys.path[:0] = [h, h + "/.."]
import wide, pair, mixfit
z = dict(np.load(sys.argv[1])); B = wide.Box(str(z["box"])); c = pair.Cell(B.N, B.b, 1., np.ascontiguousarray(z["f"].astype(float))); G = mixfit.group(B, c, z["x"][:16].astype(np.int32)); z["versions"] = G; X = np.ascontiguousarray(c.run(np.concatenate([z["x"].astype(np.int32)] * 2)[:32], pair.HOST, 3, 40, 20, 5, 0, mode=0)[3].reshape(-1, B.N)); R, p, e = mixfit.mixture(mixfit.versions(c, G, X)); print(sys.argv[1], G.shape, "overlaps", np.round((R[:, None] * p).mean(0), 2)); np.savez_compressed(sys.argv[2], **z)
