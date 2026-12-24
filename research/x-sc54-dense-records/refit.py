"""Checkpointed Newton refit of a smooth dress-3d state.  Every round saves the state, the walkers and the history,
so a killed run continues from the last saved round.
python refit.py in.npz out.npz N rs rounds tau "terms" [chains] [draws]
Environment: RATE, CAP, DAMP, SEED, MORE=1 to continue out.npz."""
import os, sys, time, numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); D3 = os.path.join(HERE, "..", "dress-3d"); sys.path.insert(0, D3); os.chdir(D3)
import fn3, opt3
a, out, N, rs, rounds, tau, terms = sys.argv[1], sys.argv[2], int(sys.argv[3]), float(sys.argv[4]), int(sys.argv[5]), float(sys.argv[6]), sys.argv[7].split()
chains = int(sys.argv[8]) if len(sys.argv) > 8 else 256; draws = int(sys.argv[9]) if len(sys.argv) > 9 else 64
ab = lambda p: p if os.path.isabs(p) else os.path.join(HERE, p); a, out = ab(a), ab(out)
g = fn3.Gas(N, rs); seed0 = int(os.environ.get("SEED", 100)); more = os.environ.get("MORE") == "1" and os.path.exists(out)
z = np.load(out if more else a); P = {k: z[k] for k in fn3.KEYS}; done = int(z["rounds"]) if more and "rounds" in z.files else 0
hist = list(z["hist"]) if more and "hist" in z.files else []
if "x" in z.files and len(z["x"]) == chains: x = z["x"]
else: x = g.sample(P, g.start(chains, seed0), seed0, 60, 1, 10, tau)[0][:, -1]
on = opt3.masks(g, terms); th = g.flat(P); keep = []
rate, cap, damp = float(os.environ.get("RATE", .7)), float(os.environ.get("CAP", .3)), float(os.environ.get("DAMP", .1))
t0 = time.time()
for it in range(done, done + rounds):
    P = g.unflat(th); xs, acc = g.sample(P, x, seed0 + 1000 * it + 7, 8, draws, 5, tau); x = xs[:, -1]
    dt, q, gain, e = opt3.step(g, P, xs.reshape(-1, N, 3), on, damp=damp, seed=seed0 + it, chains=len(xs))
    r = rate * min(1, cap / q); c = e.reshape(len(xs), -1).mean(1)
    hist.append((e.mean(), c.std() / np.sqrt(len(c)), e.std(), q)); keep.append(th.copy())
    th = th.copy(); th[on] += r * dt
    avg = np.mean(keep[-max(1, len(keep) // 2):], 0)
    np.savez(out, x=x, hist=np.array(hist), rounds=it + 1, last=th, **g.unflat(avg))
    print(f"round {it+1:3d} E {e.mean():12.1f} +- {c.std()/np.sqrt(len(c)):7.1f} sd {e.std():8.0f} step {q:.3f} forecast {gain:.1f} acc {acc[0]:.2f} [{time.time()-t0:.0f}s]", flush=True)
