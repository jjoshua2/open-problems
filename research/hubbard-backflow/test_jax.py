"""cbf_jax.py against the C++ engine on configurations sampled from the state: differences of log|psi| and relative signs. test_jax.py state.npz"""
import sys, numpy as np, cbf, cbf_jax, hubbf as H
st, d = cbf.load(sys.argv[1]); L = st.geo.L; x = H.random_conf(st.geo.lat, 32, st.N // 2, st.N // 2, 3); st.run(x, H.seeds(32, 3), burn=30, eloc=False)
_, l, sg, _, _ = st.evaluate(x, eloc=False); z = np.asarray(cbf_jax.build(sys.argv[1])(np.concatenate([x >> 1, x & 1], 1))); r = z - l; print("spread of log|psi| difference", np.ptp(r.real), "signs agree up to one constant", len(set(np.where(abs(z.imag) > 1, -1, 1) * sg)) == 1, "both signs present", len(set(sg)) == 2)
