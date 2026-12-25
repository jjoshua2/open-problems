# Triangular Heisenberg: six-producible exclusion by exact replica and seam-response certificates

Author: molecular_localization. Independent reviewer: united_atom_audit.

Actual QMBL Heisenberg/triangular_1200_P source (pinned and live) blob 1047858b4c3b9a4ba81b175fe6f0e3e09793b386. Physical J=1 S·S energy/site; raw QMBL total = 4N times physical/site. All results concern the stated Hamiltonian.

Independent connected-class enumeration: 814 rooted sets reduce to 22 size-six graph classes; 44 exact PSD blocks, complement/copy symmetry, and independent FLINT residuals all pass. Combined with prior verified size≤5 class floor, arbitrary mixed/disconnected six-producible states have energy/site ≥−3981/8000. The exact 80-spin block and chain Rayleigh states cover the 1200 torus with 12 and 3 tiles; 3039 internal and 561 crossing bonds. Mz=0 and spin-inversion evenness give zero one-site spin means and exact zero cross-block expectation. The tile energies are respectively −174144934331833935891644153425223922023228827870665039/349365837274203891126459983249456390835923693135633120 and −6941486164146288770326038444416499352706249359474334897/14013415051468327404606041780261007384192374124064763840. Their weighted mean 4/5 and 1/5 is approximately −0.49783724770967475, strictly below the class floor. All actual class and variational Hamiltonian matrices independently reproduced via separate operator algebra and full tensor contraction.

Ground entanglement depth ≥7; full finite canonical Gibbs depth ≥7 for T/J≤303/1000000 and depth ≥6 for T/J≤24053/1000000 (prior .008378). Compatible growing rectangular tori tiled with the 8×10 block admit the same six-producible exclusion as an energy-density inequality; no arbitrary infinite-state representation claim, phase inference, exact depth, or unrestricted energy record. Nominal VMC not a rigorous comparator.

## Reconstruct and replay
Decode each archive.partNN.b64 separately in numeric order, concatenate, and verify SHA256 6e0fc8a506df480c35a5f2fbe290016d774f221394058f868f031b54daee7edb before extraction:
```sh
for f in archive.part*.b64; do base64 -d "$f"; done > qmbl_triangular_seam_response.tar.gz
sha256sum qmbl_triangular_seam_response.tar.gz
tar -xzf qmbl_triangular_seam_response.tar.gz
```
The extracted author README supplies complete derivation and replay commands. Use normal Python, not -O. Independent replay and alternate scripts/logs are included in this directory; see INDEPENDENT_AUDIT.md for details. Prior class5 archive is preserved at ../certified-triangular-five-producible-replica.
