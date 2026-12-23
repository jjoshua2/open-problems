"""Energy of a saved wide-cell state with the local-energy factor, sampled directly.
python3 wide_factor.py state.npz t samples seed [out.json]     32 chains; m and q come from a first run without the factor (q = 1.5 x median of R, the rule of dress.py)"""
import sys, json, time, numpy as np, wide, pair
def main(p, t, T, seed, out=None):
    z = np.load(p); B = wide.Box(str(z["box"])); N = B.N; c = pair.Cell(N, B.b, 1., z["f"].astype(float)); t0 = time.time()
    x = np.concatenate([z["x"]] * 4)[:32]; x, o, _, _ = c.run(x, pair.HOST, seed, 60, 60, 2, 0, mode=0)
    m, s = pair.mean_se(o[..., 0]); q = 1.5 * float(np.median(o[..., 1]))
    x, o, a, _ = c.run(x, pair.factor(t, m, q), seed + 1, 100, T, 2); e, se = pair.mean_se(o[..., 3])
    h = o[:, :T // 2, 3].mean() / N if o.shape[0] == len(x) else float("nan")
    r = dict(state=p, box=str(z["box"]), sites=N, t=t, m=float(m), q=q, host=m / N, host_se=s / N, direct=e / N, direct_se=se / N, first_half=float(h), samples=int(o[..., 3].size), acc=float(np.mean(a)), seed=seed)
    print(json.dumps(r), f"{time.time() - t0:.0f} s", flush=True)
    if out: json.dump(r, open(out, "w"), indent=1)
if __name__ == "__main__": main(sys.argv[1], float(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4]), *sys.argv[5:6])
