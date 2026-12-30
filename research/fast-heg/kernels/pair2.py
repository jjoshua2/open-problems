"""Kernel for iterated backflow with pair motion (#472 and its family): the shared verifier's compiled pair2d (jjoshua2/verifier 2.10.0), unchanged."""
import sys, json, numpy as np
sys.path.insert(0, '/home/claude/vf'); import qrec_verify
V = '/home/claude/research-index/verifier/qrec_verify'
if V not in qrec_verify.__path__: qrec_verify.__path__.append(V)      # only heg_kernels comes from there: the other modules are found in vf first
class Pair2:
    _name = 'pair2d'
    def __init__(s, inst, p):
        from qrec_verify import heg_kernels as H; from qrec_verify.heg_kernels import pair2d
        q = H.numbers(p); assert pair2d.refuse(inst, q) is None, pair2d.refuse(inst, q)
        s.k = pair2d.make(inst, q); s.l = s; s.n = int(inst['params']['N_up']) + int(inst['params']['N_dn']); s.nc = 2 * s.n
    def logpsi(s, x):
        sg, la = s.k.logpsi(np.ascontiguousarray(x, float)); return np.asarray(sg, float), np.asarray(la, float)
    def lap(s, x):
        _, tl, tg, la = s.k.energy(np.ascontiguousarray(x, float)); g2 = 2 * tg; return np.array(la), -2 * tl - g2, g2
    def run(s, x, la, step, disp, logu, A):
        k, nc = logu.shape; d = np.asarray(disp).reshape(k, nc, s.n, 2); hit = np.any(d != 0, -1); one = bool((hit.sum(-1) <= 1).all()); u = np.ascontiguousarray(logu, float)
        if one: e = hit.argmax(-1); dr = (e.astype(np.int32), np.ascontiguousarray(np.take_along_axis(d, e[..., None, None], 2)[:, :, 0]), u)
        else: dr = (np.ascontiguousarray(d.reshape(k, nc, -1)), u)
        x, la, a = s.k.moves(x, la, float(step), dr, one); return np.asarray(x), np.asarray(la), np.broadcast_to(np.asarray(a) / k, (1, nc)).copy()
