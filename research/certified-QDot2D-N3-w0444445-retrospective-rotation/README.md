# Exact finite rotating-frame orbital response of a three-electron quantum dot

Actual QDot2D/harmonic_3_O_2_1_w0.444445, physical planar Coulomb repulsion, literal trap frequency ω=88889/200000 (not 4/9), full continuum, two up/one down, ℏ=1 and quantities in total effective Hartree (H*). The source blob is 26458c49d65b292ee3d36161c95946705406d585.

**For the explicit auxiliary rotating-frame Hamiltonian HΩ=H−Ω Lz, the ground-state spatial angular momentum is exactly Lz=sign(Ω), COM0 and spin1/2, for 0<|Ω|≤0.07 H*.** Ground energy is exactly E0−|Ω| there, left derivative +1 and right −1 at zero. The first distinct excited orbital state is exactly the opposite L partner for 0<|Ω|≤0.02 H*, with gap exactly 2|Ω| (both states spin doublets).

The independent exact-margin review strengthens these to strict open ranges
- 0<|Ω|<0.071947375009589 H* for aligned ground,
- 0<|Ω|<(0.071947375009589/3) H* for the opposite first distinct excitation.

No equality at these stronger endpoints is asserted, nor are they proven actual level-crossing values. At Ω=0 the L±1 levels are both ground, fixed-M dimension2/full spin dimension4; the first *distinct* excited level is above the pair by ≥0.04838053866342 H*. At nonzero rotation within the certified windows, both ground and opposite orbital partner each have fixed-M dimension1/full spin doublet. No spin Zeeman effect.

## Proof
The previously independently certified whole physical angular spectrum has E0≤3.244759102854653 H*, unique fixed-M L±1 partner rays, the other |L|1 floor3.494123018517573, L0 floor3.293139641518073, |L|2 floor3.316706477864242, COM0 |L|≥3 floor3.582807502320342, and COM-excited floor3.563955738 (inherited exact lower bounds). Rotation shifts each L level by −ΩL because isotropy makes H commute with Lz, and does not mix spin/COM. For m=|L|≤5 apply the corresponding lower and COM-excited floor. For m≥6 the free oscillator inequality Hosc≥ω(3+m) (Coulomb positive) makes the rotated energy bound increase with m when |Ω|<ω. This excludes every angular magnitude, even unbounded high L. The form bound ensures semibounded confining HΩ and discrete spectrum for |Ω|<ω. The minimum certified competitor margins at the closed .07 and .02 windows are respectively .001947375009589 and .011947375009589 H*. Exact all competitor rows and the strict open thresholds independently matched prior certificates; no new solve or fit.

Finite response to explicitly defined rotating-frame perturbation, **not** a physical magnetic-field calculation (the actual field entails minimal coupling, diamagnetic and possibly spin terms), macroscopic phase transition, spontaneous order, or new official leaderboard score. Ground E0 value and prior zero-field energy intervals unchanged.

[Independent mathematical and source review](evidence/REVIEW.md), [exact margins](evidence/MARGINS.json), [source bindings](evidence/SOURCE-PINS.txt). Exact retrospective archive SHA256 of FINAL.sha256 bd904e9e47d2410b2461dfc22978e415b0973b6203ff016b3e7692e9641a9e06. Full original evidence preserved; replay:
```sh
cd evidence
sha256sum -c FINAL.sha256
python3 -B margins.py | cmp MARGINS.json -
```
