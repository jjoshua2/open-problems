"""kagome16 with L inside: the stored certificate plus the matrices L of my rerun, written in the author's own format (steps of 2^-16, lower triangles, byte planes, lzma).
check.py then needs no search: the replay is short and gives the same digits every time.
usage: python3 store_L.py L.pkl OUT.npz"""
import lzma, pickle, sys
import numpy as np
L, = pickle.load(open(sys.argv[1], "rb"))
d = np.load("/tmp/entropy_breaker_copy/certificates/kagome16.npz", allow_pickle=False)
val = np.concatenate([np.rint((L[q] + L[q].T)[np.tril_indices(len(L[q]))] / 2 * 2 ** 16).astype(np.int32) for q in sorted(L)]).view(np.uint32)
raw = np.concatenate([(val >> 8 * b & 255).astype(np.uint8) for b in range(4)]).tobytes()
np.savez(sys.argv[2], head=d["head"], data=d["data"], L=np.frombuffer(lzma.compress(raw, preset=6), np.uint8))
import os; print(os.path.getsize(sys.argv[2]) / 1e6, "MB")
