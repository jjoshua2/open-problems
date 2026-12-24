import numpy as np, json
S = np.load('/workspace/c01_58_90/final_e/plateau_120_135.npz')
X = S['X']; nb, nch = X.shape[:2]
order = [(0, 0), (1, 0)]
for k in range(nch):
    for j in range(nb):
        c = (11 * k + 5 * j) % nch
        if (j, c) not in order: order.append((j, c))
assert len(order) == nb * nch and len(set(order)) == nb * nch
Xs = np.array([X[b, c] for b, c in order])[:, None, :]
lp = np.array([S['lp_s'][b, c] for b, c in order])[:, None]
np.savez('/workspace/c01_58_90/final_e/plateau_ordered.npz', X=Xs, lp_s=lp)
json.dump([dict(i=i, block=int(b + 120), chain=int(c)) for i, (b, c) in enumerate(order)], open('/workspace/c01_58_90/final_e/order_map.json', 'w'))
print(Xs.shape); print([(b+120, c) for b, c in order[:40]])
