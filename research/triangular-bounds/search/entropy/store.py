"""Whole numbers for ../../lower/entropy/floor.py from a state of search.py:  python store.py s16.pkl c16_J2_0.npz [step=5e-5] [beta=1]
Only the operators X_j, T and J2 are kept.  floor.py finds L again and proves the floor for exactly the stored numbers, so rounding them cannot spoil
the proof, only change the floor a little.  Slow modes amplify it: a step of 5e-5 to 2e-4 (in units of T) costs about 1e-5."""
import os, pickle, sys
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..', 'lower', 'entropy'))
import numpy as np
import floor as F

def main(state, out, step=5e-5, beta=1.):
    q = pickle.load(open(state, 'rb')); N = len(q['P']); F.use(*F.CLUSTERS[N]); assert [tuple(p) for p in q['P']] == F.SITES
    J2 = F.Fraction(q['J2']).limit_denominator(64); T = round(q['T']*2**20)/2**20; print('J2', J2, 'T', T, 'value of the search', q['value']); data = {}
    for j, ((R, h), (R2, I, kept), x, c, p) in enumerate(zip(F.OVERLAPS, q['over'], q['X'], F.CLASSES, F.PAIRS)):
        assert [tuple(z) for z in R2] == R and [tuple(z) for z in I] == [h(z) for z in R]
        y = {S: (v+v.T)/(4 if kept else 2)/T for S, v in x.items()}; cl = F.classes(R, c, beta, 5+j); ref, order = F.plan(cl, p)
        v = np.concatenate([(t*(cl[S, a][1].T@y[S]@cl[S, b][1]))[i, k] for S, a, b, i, k, t in ref])[order]; i = np.rint(v/step).astype(int)
        data[f'X{j}'] = i.astype(np.int32 if abs(i).max() > 32767 else np.int16)
        print('overlap', j, 'of', len(R), 'sites:', len(i), 'numbers, largest', abs(i).max(), ', changed by the rounding by %.1e of their norm' % (np.linalg.norm(i*step-v)/np.linalg.norm(v)))
    np.savez_compressed(out, cluster=np.int64(N), J2=np.array([J2.numerator, J2.denominator]), T=np.int64(round(T*2**20)), step=step, beta=beta, **data); print(out, os.path.getsize(out), 'bytes')

if __name__ == '__main__': main(sys.argv[1], sys.argv[2], **{k: float(v) for k, v in (a.split('=') for a in sys.argv[3:])})
