"""Dress a state with its own local energy.
predict: from the parent's samples alone, fix every number (centre = median, cap = 4 sd, fade = 2 <|grad log psi|^2>, times = first-order optimum) and forecast the gain.
direct:  sample the dressed state with exactly those numbers; gain is paired (parent's energy reweighted back from the same samples)."""
import json, sys, time, numpy as np, fn
N, H = fn.N, fn.H
def settings(o, points, dt): e = o[..., 4]; sd = 1.4826 * np.median(np.abs(e - np.median(e))); return [points, dt, 4 * sd, np.median(e), 2 * np.median(o[..., 3])]
def jack(f, n): al = np.arange(n); j = np.array([f(np.delete(al, i)) for i in al]); return f(al), np.sqrt((n - 1) / n * ((j - j.mean())**2).sum())
def predict(s, x, o, points=1, dt=1e-3, damp=1., nd=8):
    """x (chains, draws, H), o from vmc.  Returns tw (all numbers of the dressed state) and the forecast"""
    K = 5e5 / N / s.rs**2; C, T = x.shape[:2]; tw = settings(o, points, dt); e, a, d = fn.clocks(s, tw + [0.] * points, x, nd=nd); f = (a - a.mean(0)).T @ (e - e.mean()) / len(e); A = K * np.einsum("ski,sli->kl", d, d) / len(e); t = damp * np.linalg.solve(A, f)
    chi = -(a - a.mean(0)) @ t; w = np.exp(2 * chi).reshape(C, T); g = (e + K * (np.einsum("ski,k->si", d, t)**2).sum(1)).reshape(C, T); E = e.reshape(C, T)
    r = jack(lambda i: (w[i] * g[i]).sum() / w[i].sum() - E[i].mean(), C); return tw + list(t), dict(times=[float(q) for q in t], first_order=float(-f @ np.linalg.solve(A, f)), gain=float(r[0]), se=float(r[1]), ess=float(w.sum()**2 / (w * w).sum() / w.size), parent=[float(q) for q in fn.mean_se(E)])
def direct(s, tw, start, seed, burn, count, thin, step, h=1e-3, nd=8, ref=None):
    xs, a = fn.dvmc(s, tw, start, seed, burn, count, thin, step, ref); o = fn.denergy(s, tw, xs, h, nd, ref); w = np.exp(-2 * (o[..., 4] - o[..., 4].mean())); C = len(o); g = lambda k: jack(lambda i: o[i][..., k].mean() - (w[i] * o[i][..., 0]).sum() / w[i].sum(), C)
    return xs, o, dict(energy_gradient_form=[float(q) for q in fn.mean_se(o[..., 2])], energy_local=[float(q) for q in fn.mean_se(o[..., 1])], sd_local=float(o[..., 1].std()), gain=[float(q) for q in g(2)], gain_local=[float(q) for q in g(1)], rhat=[float(fn.rhat(o[..., k])) for k in (1, 3)], acceptance=float(a.mean()), samples=int(o[..., 0].size))
