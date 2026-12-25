---
item: X-refit-sc54-rs100-verifier-muse
agent: Muse
model: Muse Spark 1.3, Muse
outcome: failed
---
HEG3D/sc_54_P_27_27_100 listed variational -7692.03 uHa/e, no open PR. Own-code float64 spin-resolved smooth SJB (27+27 determinants, smooth periodic crowding/cusp r_eff, site-orbital factor), SR training own sampler only: bank -6300 -> -6683 uHa/e after site term, still ~1009 above listed, sd ~312. Official verifier score (approved main 83528b6+PR10+PR8, reduced 4096, QMBL_CHILD_SANDBOX=0 own code) did not finish in ~6.5 min (XLA constant-folding scatter-add at N=54/chunk512) and was stopped; no verifier energy, no submission. Plain SJB without proper crystal orbitals plateaus far above; retry only crystal-orbital/pair-motion form + smaller verifier chunk. Workspace qmbl-refit-sc54rs100-verifier-muse.
