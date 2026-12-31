"""Carry a cbf state to a torus of another width: widen.py in.npz out.npz lx ly [h_par.pkl [counts]].
At 1/8 holes the stripe is insulating: every momentum along x holds 14 electrons per 16 rows. Without h_par.pkl the orbitals come from the occupied projector by
displacement (cbf_transfer.extend). With it they are the lowest states of the fitted one-body Hamiltonian (meanfield.py) at each momentum separately: filled
globally, its bands cross between the old momenta and 16 sites across get the wrong count.
Pair factors and outer hopping come from meanfield.tables."""
import pickle, sys, numpy as np, cbf, cbf_transfer, meanfield

def filling(st):
    """electrons per momentum along x and 16 rows; the translation also flips the in-plane moment, so spin down carries (-1)^x"""
    g = st.geo; P = (st.Phi @ np.linalg.pinv(st.Phi)).reshape(2, g.lx, g.ly, 2, g.lx, g.ly); x = np.arange(g.lx)
    same = [[np.trace(P[s, x, :, s, (x + d) % g.lx], axis1=1, axis2=2).sum() for d in x] for s in (0, 1)]      # sum over x of tr P(x, x + d)
    return np.fft.fft(same[0] + (-1.0) ** x * same[1]).real / g.lx * 16 / g.ly

def widen(st, lx, ly, par=None, counts=None):
    """counts: electrons per momentum, see meanfield.by_momentum"""
    g = st.geo; assert ly % (2 * g.lam) == 0 and g.ly % (2 * g.lam) == 0; G = cbf.Geo(lx, ly, st.geo.lam, 0, st.geo.rb); b, k = meanfield.tables(st, G)
    if par is None: return cbf_transfer.extend(st, ly, lx, b=b, pair=k)
    N = st.N * G.L // st.geo.L; return cbf.State(G, N, meanfield.orbitals(par, G, N, even=True, counts=counts), b, U=st.U, t2=st.t2, prof=st.prof.reshape(g.lx, g.ly)[G.lat.x % 2, G.lat.y % g.ly], **k, **{q: getattr(st, q) for q in ("f0", "fm", "hop", "kap", "ja")})

if __name__ == "__main__":
    st, _ = cbf.load(sys.argv[1]); par = pickle.load(open(sys.argv[5], "rb")) if len(sys.argv) > 5 else None; new = widen(st, *map(int, sys.argv[3:5]), par, *sys.argv[6:7]); print("filling", filling(new).round(3)); new.save(sys.argv[2], it=0)
