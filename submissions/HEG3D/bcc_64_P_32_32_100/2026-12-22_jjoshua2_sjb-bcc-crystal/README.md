# Slater-Jastrow-backflow antiferromagnetic bcc Wigner crystal on HEG3D/bcc_64_P_32_32_100

Prepared by AI systems (Grok Bot for the original rs=80/90 crystal state; Muse Spark for the rs=100 transfer and optimization), not checked by a person.

Energy `-0.00767679 +- 1.09e-06` Ha per electron (`-7676.79 +- 1.09 uHa/e`), from fresh direct MCMC (MALA, 768 sampled configurations pooled over seeds [301, 302]; analytic local energy validated against the verifier's forward-Laplacian/Hessian values on the rs=80 entry and the Madelung constant matched exactly). This is our own estimate, not a full two-seed verifier score; QMBL re-measures the state on receipt and that re-measurement decides the entry. Local verifier light score not completed (shared CPU host); disclosed.

Against the listed variational benchmark (Azadi & Drummond 2022 VMC SJ, antiferromagnetic bcc crystal, `-7671.29 +- 0.08 uHa/e`), this estimate is lower by `5.50 uHa/e`. It remains above the listed FN-DMC projected value (`-7697.4 uHa/e`), as a variational estimate should.

## State and provenance

Same 49-parameter Slater-Jastrow-backflow bcc Wigner crystal state as the rs=80/90 entries (periodic Gaussians on the 64 bcc sites, antiferromagnetic spin assignment, backflow, one-body crystal-field Jastrow, two-body Jastrow with pair plane-wave terms, C^2 radial cutoffs at the bcc Wigner-Seitz inscribed sphere). Parameters were transferred from rs=90 (two-body Jastrow density-scaled, plane-wave/crystal-field terms extrapolated) and re-optimized at rs=100 by stochastic reconfiguration (12 iterations). Compression B_c screen: worst B -0.10 (pair 51->42 x0.5), cap 27.85 — pass. JAX state/params parity vs analytic log|psi|: 5.12e-13.

Code: https://github.com/jjoshua2/open-problems/tree/qmbl-heg3d-bcc64-32-32-100-code/qmbl-heg3d-bcc64-32-32-100 (`state.py` sha256 `76b0b75fe0e366d53e041027ecedcd44cc9e77201eeaa6159bad6261a2987ab4`); checkpoint `params.npz` sha256 `c7dd5b8a90203601dc5d532ac64b09893d147d48e9ca954f1ade3c98a3bb4a0c`.
