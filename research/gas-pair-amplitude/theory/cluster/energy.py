"""total energy of the transcorrelated equations against the strength x of the pair function in the exponent. usage: energy.py lattice N_up rs qJ qS dL top "x1 x2 .." E_HF"""
import sys, time, numpy as np
from cell import TC
from tcd import TCD, square
lattice, up, rs = sys.argv[1], int(sys.argv[2]), float(sys.argv[3]); qJ, qS, dL, top = map(float, sys.argv[4:8]); xs = [float(a) for a in sys.argv[8].split()]; EHF = float(sys.argv[9]); t = time.time()
s = TC(lattice, up, up, rs, qJ, qS, dL, top=top, rounds=1, same=True); s.carry_over(.5); w = s.waves[(s.waves ** 2).sum(1) <= top * (1 + 1e-9)]; zero = np.zeros((64,) * 3); hf = TCD(w, up, rs, s.b, top, zero, zero).ref / rs ** 2 / s.N; out = []
for x in xs: g = s.grid(s.u) * x; c = TCD(w, up, rs, s.b, top, g, square(g, s.b)); c.solve(); out.append(EHF + c.energy(c.T) - hf)
print('rs %g N %d top %g:' % (rs, s.N, top), ' '.join('%g:%.6f' % a for a in zip(xs, out)), '| %.0f s' % (time.time() - t), flush=True)
