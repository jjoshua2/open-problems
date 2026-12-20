# Tangent density-scaled transferred SJB + reciprocal/quarter + flat-profile correction, identical shadow layer composed twice, on HEG2D/square_74_P_37_37_20

State: base checkpoint tangent density-scaled (t=2) from the 74-balanced
rs=10 single-source portable-transfer model (no fitting at rs=20);
reciprocal motion-amplitude layer A=2P+Q/2 (p=1+rs/20=2) with quarter
radial term, plus flat-profile wavelength correction
W+(q2/4-q4/48)H(q) (mode-bank vector [1,0,0,1/4,-1/48]), and the
identical layer operator composed twice (nested recover):
psi2(y) = psi1(L*recover(y/L)) * exp(log_change(x) - radial(Lx)
+ amplitude(x) + radial(y)), x = recover(y/L), psi1 the single-layer
state of PR #57. Same checkpoint as #57
(sha256 f154f6c82f5182ea21c557ebababe9d1670a67d37aecf127117f5a7d4c986344);
only the composition changes. Self-contained state.py (erf/erfc via
incomplete gamma for verifier export allowlist).

Entrant energy -0.04629463 +/- 0.00001669 Ha/electron (direct MCMC
sampling of the composed state: 24 chains x 2400 all-electron
Metropolis steps, acceptance 0.393, 1440 retained; FD local energies
on 384-config subset, chain-block SE; split R-hat 0.976, E_loc std
362 microHa/electron, no FD sign flips), vs #57 single-layer claim
-0.04623567 +/- 0.00002395 (gain ~59 microHa/electron) and listed
classic Tanatar-Ceperley -0.045845 / Kwon-Ceperley-Martin -0.045840
(no patunz/modern row): about 450 microHa/electron below listed.
Reweighting cross-check from archived base draws (480 configs,
ESS 0.416): -46299.6 +/- 30.1 microHa/electron, layer2 gain
44.1 +/- 24.0 over single layer, consistent with direct sampling.

Compression safeguard: B_c worst packaged state (8 configs)
-9863/-3631/-291 at c=0.14/0.5/0.85. Pass with huge margin.
No uncapped positive quadratic term.
Parity: packaged JAX vs independent C implementation max |dlog|
6.5e-4 (n=8, sign match; C uses truncated log_change modes and
3-iteration recover, packaged state is the exact definition).

AI involvement: prepared by Muse (Muse Spark) at the account owner's
direction. This entry supersedes PR #57 (same instance, single-layer
state); posted with owner approval knowing superseding resets queue
position. Identical layer3 composition was tested: gain
+2.0 +/- 7.1 microHa/electron, so composition has saturated and
layer2 is the converged form.

Local verifier light score not completed on shared CPU host; not
claimed. QMBL re-measurement decides.
