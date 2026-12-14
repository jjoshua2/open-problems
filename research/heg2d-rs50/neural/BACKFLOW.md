# Neural backflow pilot (HEG2D, rs=50)

Frozen reference: neural Jastrow state `refine_frozen.npz` (945 fitted parameters, earlier 49-parameter submission unchanged). Add a smooth periodic vector displacement to the original backflow coordinates used by the two Slater determinants only; keep all earlier Jastrow terms frozen. Six spin-resolved radial vector channels are gated by a constant and eight fixed tanh features of the local radial environment. Optimize their 54 readout coefficients by stochastic reconfiguration. This is a fixed-feature neural backflow pilot, not a fully trained deep network. Zero readout recovers the prior neural state exactly.

The checkpoint is stored as the unchanged neural base plus exact float64 coefficients. Reconstruct locally:

```sh
python materialize_backflow.py
python check_backflow.py --state bf1_avg.npz
python compare_backflow.py --state bf1_avg.npz --chains 32 --samples 512 --out bridge1
```

Training reproduction:
```sh
python train_backflow.py --iters 12 --chains 24 --samples 128 --out bf1
python average_backflow.py --out bf1_avg.npz bf1_0{06,07,08,09,10,11}.npz
```

Training seed 983121; 36,864 sampled training configurations, 100.68 seconds wall time on four CPU cores including compile; 12 readouts, averaged checkpoints 6–11 without selecting the best noisy batch. Independent bridge-mixture evaluation used seed 844901, 32 chains × 512 samples, burn 12000, thin 26. Both energies are weighted by bounded posterior mixture fractions with independent-chain/block uncertainty; this avoids unbounded ordinary reweighting near moved nodes.

Candidate minus neural Jastrow: -3.2001689107344355e-7 ± 6.602083617363033e-8 Ha/electron (4.85 SEM). Weight ESS fractions 0.99967 and 0.99958; serial correlation separately addressed in SEM. Absolute energies -0.01980173034 ± 1.63248e-6 (candidate), -0.01980141032 ± 1.64080e-6 (reference). This is a small positive pilot, not an official verifier result.

Analytic energy and parameter derivatives checked on three configurations with a nonzero random readout: max energy difference 5.66e-16 Ha/electron, max parameter gradient difference 3.30e-12, and sign, exchange, periodicity, and zero-residual tests passed. The local paired comparison took 103.55 seconds. No GPU. Earlier neural candidate official verifier results tracked separately.

Next: independent direct sampling and higher-statistics refinement, with a preselected average and fresh-seed comparison; retain original if the improvement does not replicate.
