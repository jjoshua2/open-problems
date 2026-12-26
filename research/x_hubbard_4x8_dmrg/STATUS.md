# X-hubbard-4x8-4x12-dmrg checkpoint

Claim: research-index d15dfd1ff. Status remains open.

Eligibility (qmbl/data/Hubbard): none of the four rows has a bound_type == exact row.
Listed variational totals:
- Hubbard/rectangular-4x8_32_PO_14_8: -23.5645
- Hubbard/rectangular-4x8_32_P_14_8: -24.586784
- Hubbard/rectangular-4x12_48_P_21_8: -36.7776 (not run yet)
- Hubbard/square_36_O_17_8: -20.1564036 (not run yet)

Validation of reused strips.py SU(2) Hubbard DMRG:
- square_16_O_8_8 D=800: -6.80838531 (exact -6.808414466441979)
- square_16_O_7_8 D=800: -10.12132840 (exact -10.121893695594153)

Cylinder rectangular-4x8_32_PO_14_8, column order, totals:
- D=50  -22.73782849
- D=100 -23.14197416
- D=200 -23.30308257
- D=400 -23.37177146
- D=800 -23.39916478  (0.1653 above listed -23.5645)
- D=1000 two-site, one sweep only: -23.4031319971, then stopped because peak RSS was 1,352,492 kB
Extra noisy sweeps at D=800 stayed at -23.39916.
D=1200 continuation stopped at peak RSS 1,391,424 kB, over the 1.3 GB cap.

Torus rectangular-4x8_32_P_14_8, column order, totals:
- D=50  -22.74753332
- D=100 -23.27336172
- D=200 -23.68234204
- D=400 -23.99248022
- D=600 -24.11533470  (0.4714 above listed -24.586784)
Peak RSS of the D=600 run: 735,848 kB.

No state is below its listed variational energy, so nothing was exported and op_verify was not run.
No pull request opened.
