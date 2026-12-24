# N-06: Lanczos steps on the 4x16 PO Hubbard cylinder at U = 2

Host: unrestricted Hartree-Fock Slater determinant times a Jastrow factor (orb_uhf_<nf>.npz, jastrow_uhf_<nf>.npz), Nf electrons per spin, nf = 26, 28, 30, 32.
Krylov moments of the host are evaluated exactly on configurations sampled from |psi0|^2 (lanczos.py, engine.py) and stored per sample in data/krylov_uhf_<nf>_seed11.npy, columns [b1 = local energy e, b2, b3, b2^2, b2*b3, e].

engine.py includes the near-node fallback in hop_ratio_and_update (Sherman-Morrison divides by ~0 near nodes; the fallback uses log-dets and a direct inverse), plus a fix so the fallback computes the ratio before testing |ratio| < 1e-10. The sampled rows for nf = 32 (indices >= 211) were produced with the fallback; the fix does not change any checked Krylov row (cmp_fix.py, max diff 0).

final_table_n06.py: final bootstrap analysis (2000 replicates). Centred/scaled Gram-matrix Lanczos, L = 1 and L = 2, primary moments 'b' (unbiased local-power: mu2=<b2>, mu3=<b3>, mu4=<e b3>, mu5=<b2 b3>). Physical root: lowest root with host weight >= 0.05 and energy > host - 3, else largest-weight root. Outputs: final_table_n06.txt, final_table_n06.json.
diag_infl.txt: single-sample influence and block-jackknife checks.

Reproduce: cd research/n06-hubbard-4x16-u2 && python final_table_n06.py 2000
