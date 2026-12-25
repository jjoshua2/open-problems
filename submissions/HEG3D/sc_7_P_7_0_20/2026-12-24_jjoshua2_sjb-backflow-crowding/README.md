# Slater-Jastrow-backflow with capped crowding on HEG3D/sc_7_P_7_0_20

Prepared by Muse (Muse Spark 1.3) at the account owner's direction, not checked by a person.

Energy `-0.03394932 +- 0.00001170` Ha per electron (`-33949.32 +- 11.70 uHa/e`, chain-mean SE), from fresh direct all-electron Metropolis MCMC pooled over seeds 101/202/303/404 (25600 configurations, 256 chains; seed means -33968.80, -33931.62, -33956.67, -33940.20 uHa/e; acceptance 0.49). This is our own estimate, not a full verifier score; the full verifier was not run, disclosed. QMBL re-measurement decides the entry.

Against the listed variational benchmark (Wilson et al. WAP-net n_d=8, `-32268.95 uHa/e`; FN-DMC projected row `-32266.50 uHa/e`), this estimate is lower by `1680.37 uHa/e`. The margin is large; we audited it before submitting (below) and disclose the checks so re-measurement can confirm or refute.

## State and provenance

30-parameter Slater-Jastrow-backflow built and SR-refit from scratch at rs=20: closed-shell plane-wave determinant (0, +-ex, +-ey, +-ez) with real orbital dressing (3 shells), pair Jastrow polynomial with like-spin cusp 1/4 (8 free coefficients), backflow polynomial (8), Fourier pair shells |m|^2=1..6 (6), capped three-body crowding `0.5*tanh(w_i/0.5)` at five widths (5). Three SR rounds from a bare Jastrow start (initial -28191.9 uHa/e); later SR candidates did not improve on fresh banks, so the round-2 state is submitted.

Audits: Ewald potential kappa-independent to 1e-13 Ha over kappa*L=2..6, Madelung xi=-0.04600581 Ha vs -2.837297/L; determinant is real up to a constant phase (conjugate-symmetric shell), so the log|psi| kinetic formula is exact a.e.; finite-size Hartree-Fock for this cell is -27956 uHa/e analytically (T=4447, Madelung -23003, exchange -9400 uHa/e), so the correlation gain is ~5993 uHa/e, in line with polarized correlation at rs=20. Compression B_c: mean -2.18 at c=0.9 falling to -106.11 at c=0.15, max 1.93 at c=0.9, no positive B at c<=0.7. Crowded starts: 0.3-box -33943.10+-20.31 and 0.15-box -33904.86+-24.76 uHa/e, consistent with fresh uniform starts. Exported-state log|psi| parity vs training code 2.7e-6 (float32).

Code: https://github.com/jjoshua2/open-problems/tree/9d54e71ed3d90bc75253b2bdc1b09b704ffdf4aa/qmbl-heg3d-sc7-7-0-20 (`state.py` sha256 `fc264351964c77ca954f79fed3706512bd1e0766d94b0b8f490cea1ecfb5c504`); checkpoint `params.npz` sha256 `4da60aa45e8580beca874bcfdacfa141566e0f6e4eb4b25f12931075fe94c322`.
