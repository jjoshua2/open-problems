"""average of runs that share a common beginning: avg2.py out.npz run1.npz run2.npz ... (steps after the shared part enter with weight 1/n)"""
import sys, numpy as np, cells as J
out, R = sys.argv[1], sys.argv[2:]; ref = J.Ref(8); T = [J.tail(ref, r) for r in R]; C = [J.coefs(r) for r in R]; n = 0; w = 1 / len(R)
while n < min(len(h) for _, h in T) and all(np.array_equal(T[0][1][n], h[n]) for _, h in T): n += 1
print("shared orbital steps", n, "of", [len(h) for _, h in T], "cosine of the coefficients", C[0][0] @ C[1][0] / np.linalg.norm(C[0][0]) / np.linalg.norm(C[1][0]), "c0", [c[1] for c in C])
z = np.load(R[0]); np.savez(out, th=w * sum(t for t, _ in T), ths=(w * sum(t for t, _ in T))[None], hist=np.array(list(T[0][1][:n]) + [w * h for _, H_ in T for h in H_[n:]]), cs=(w * sum(c[0] for c in C))[None], c0s=np.array([w * sum(c[1] for c in C)]), cells=z["cells"], lam=z["lam"], x0=z["x0"])
