import numpy as np, sys
sys.path.insert(0, "../dress-3d"); import fn3
K = ("u", "h", "p", "ps", "fg", "fv", "ft", "fs", "f0", "orb", "flow")
for rs in ("0.5", "1", "2"):
    z = np.load(f"snap/r38_{rs}_final.npz"); np.savez(f"ckpt/start54_{rs}_from38.npz", **{k: z[k] for k in K})
    t = np.load("snap/claude_three54_3.npz"); np.savez(f"ckpt/start54_{rs}_three3.npz", **{k: t[k] for k in K})
print("ok")
