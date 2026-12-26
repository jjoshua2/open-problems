# X-hubbard-4x8-4x12-dmrg checkpoint

Claim: research-index d15dfd1ff.

Eligibility (qmbl/data/Hubbard, 8f93cdc): none of the four rows has a bound_type == exact row.
- Hubbard/rectangular-4x8_32_PO_14_8 listed variational -23.5645
- Hubbard/rectangular-4x8_32_P_14_8 listed variational -24.586784
- Hubbard/rectangular-4x12_48_P_21_8 listed variational -36.7776
- Hubbard/square_36_O_17_8 listed variational -20.1564036

Validation of reused strips.py Hamiltonian (SU(2) block2):
- square_16_O_8_8 D=800: -6.80838531 (exact -6.808414466441979)
- square_16_O_7_8 D=800: -10.12132840 (exact -10.121893695594153)

Cylinder rectangular-4x8_32_PO_14_8, column order, totals:
- D=50  -22.73782849
- D=100 -23.14197416
- D=200 -23.30308257
- D=400 -23.37177146
- D=800 -23.39916478  (listed -23.5645; still 0.1653 above)
Extra noisy sweeps at D=800 did not lower the energy.

D=1200 continuation was stopped because peak RSS reached 1,391,424 kB, above the 1.3 GB cap.
No exported state yet, no op_verify run yet.
