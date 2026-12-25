# Slater-Jastrow-backflow with capped crowding on HEG3D/sc_19_P_19_0_100

Prepared by Muse (Muse Spark 1.3) at the account owner's direction, not checked by a person.

Energy `-0.00774118 +- 0.00000105` Ha per electron (`-7741.18 +- 1.05 uHa/e`, chain-mean SE), fresh direct all-electron Metropolis MCMC pooled over seeds 101/202/303/404 (3840 configurations, 128 chains; seed means -7739.73, -7738.38, -7745.47, -7741.16 uHa/e; acceptance 0.284). Own estimate, not a full verifier score; full verifier was not run, disclosed. QMBL re-measurement decides.

Against the listed variational benchmark (-7717.605 uHa/e), lower by 23.58 uHa/e.

## State

33-parameter (31 active) Slater-Jastrow-backflow SR-refit from scratch: closed-shell plane-wave determinant (|n|^2<=2) with orbital dressing, pair Jastrow (long-range polynomial, zero slope at origin, plus short-range cusp term `-A exp(-r/(4A))` with like-spin cusp slope +1/4), backflow polynomial, Fourier pair shells |m|^2=1..6, capped three-body crowding `0.5*tanh(w_i/0.5)` with smooth periodic kernels.

Audits: Ewald xi*L=-2.83729748; exported-state parity 1.4e-14 (float64); periodicity/swap <=1.4e-14; compression B_c max -6.85 (c=0.9) to -417.07 (c=0.5), no positive B; crowded starts 0.3 box -7745.25+-1.82, 0.15 box -7736.43+-1.75 uHa/e, consistent with fresh pooled value. No erf/asinh. Checkpoint .npz sha256 `3ad2ab376e8371a9e3c8544b01786909b40a631ba8f27f2bc0e58369ec20b1f2`.
