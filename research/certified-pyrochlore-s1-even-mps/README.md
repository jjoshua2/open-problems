# Exact same-shape directly projected 288-spin pyrochlore S=1 upper

Physical U=−1462948907/10^9 (−1.462948907), raw ×4=−5.851795628, gain .000353692 over prior independently certified −1.462595215. Actual QMBL source 01d13f6993f650371be90c57fb622f8605c7de65. Same 288-spin shape, MPS χ40, same exact 96 raw columns/90 orthonormal numerical rank, same Hamiltonian. Independent exact reverse all four integers and literal tori geometry checks pass. Lower −1.6465 unchanged. Nominal −1.490(1) remains numerically stronger, no nominal record or phase. See [independent audit](INDEPENDENT_AUDIT.md), [previous exact 288-spin certificate](../certified-pyrochlore-s1-tdl-mps-288), [reusable exact charge-block method](../methods/exact-mps-u1-charge).

Proof archive reconstruct (from this folder):
```sh
for f in witness/part-{00..16}.b64; do base64 -d "$f"; done > qmbl_pyrochlore_even_frozen.tar.gz
base64 -d author_receipt.b64 > qmbl_pyrochlore_even_receipt.tar.gz
sha256sum qmbl_pyrochlore_even_frozen.tar.gz qmbl_pyrochlore_even_receipt.tar.gz
mkdir -p qmbl_pyrochlore_even_frozen qmbl_pyrochlore_even_receipt
tar -xzf qmbl_pyrochlore_even_frozen.tar.gz -C qmbl_pyrochlore_even_frozen
tar -xzf qmbl_pyrochlore_even_receipt.tar.gz -C qmbl_pyrochlore_even_receipt
cd qmbl_pyrochlore_even_frozen
sha256sum -c SHA256SUMS
OPENBLAS_NUM_THREADS=1 python -B certify_generic.py . --witness selected_integer.json --mode sparse
```
NumPy and python-flint, normal Python assertions enabled. Archive SHA398347094d48accc280a3b147dc4e24fd58eabbf8acfe576744f63504e172a40, receipt SHA3ce81d371be25fed2d2e22a04cf16dc7fe8bc1178dd6f5084860cec198dc8f9e. Each armor individually decoded in [manifest.json](manifest.json) order. Cold checker regenerates local matrices, no unverified cache. Independent reverse uses prior byte-identical **independently certified** cache SHA16b5fa82283424bb606563d9fa445ca7539a189f8de36206f216af1debc95289 (from exact charge-block method archive pyroF_warm.json); copy to qmbl_pyrochlore_even_transfer/local_exact.json and prior-method folder qmbl_exact_mps_charge_frozen/pyroF_warm.json. From shared extraction parent, run audit_geometry.py, audit_mask.py, audit_reverse.py (one thread, python-flint). Local numerical-control files needed for audit_float_controls.py and audit_freeze.py are optimizer outputs generated from earlier archived warm source, not needed for exact certificate. Audit scope details in independent audit; raw reverse output includes repaired only post-contraction variable-shadow lookup.

Prior identical local tetra PSD inequalities transfer to μ≤537051093/250000000 and averaged p1≥.022250456798, p≥2≤.3506193029216, p0≤2/3, p3≤.1052522341, p4≤.060431888. Preserve physics attribution to prior exact local proof, no new phase or actual finite-temperature threshold. Numerical direct projected vs matched ordinary 48-update control improves projected energy by ≈.00028478, despite unprojected state worsening; previous projected baseline≈.00035370 higher. Only selected integer state certified exactly.
