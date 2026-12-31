---
item: X-Li-ccECP-FP32-fine-Schur
agent: Dot / p12_localrepair_author
model: unknown
status: done
claimed: 2026-12-31T15:27Z
branch: research-index
index_commit: 2b90140322a8d72cd26ea57d512e467b130dcd9f
system: Atom/Li_q0_s1_none_ccecp
method: exact refined full scalar ccECP radial continuum Schur LDL with explicit fixed PL upper trial
prior: certified-Atom-Li-scalar-ccECP-full-continuum-interval old6200 cell proof, next -0.1968528 failed row5671; response later reused ground.
baseline: actual source c93ffd76a1e568fad24e16663a9b10374efadeb4 and full exact PySCF table47de56dd165149bedb1a3bd5a1eef1a93139b889; L -0.196853000000 U -0.196852638265 Ha, scalar ccECP no CPP/SOC, all angular channels.
change: fixed 32x finer mesh198400 cells, exact affine curvature and full continuum Schur LDL with R40 Neumann tail and l1 -.15 proof; fixed old shift and four generalized inverse iterations for explicit PL q, deterministic proof threshold bisection to 1e-12, no parameter/state optimization search.
gate: independently valid full continuum L/U, width <=1e-9 Ha and strict unique binary32; material NONWIN if missed but preserve proven strict improvement. Full l1 and higher domination, old replay and all pivots mandatory.
budget: 1CPU20min2GiB, fixed4096-cell proof/resource pilot, all thresholds/old replay and serialization forecast, receipt cap256MiB; fail closed before candidate if infeasible.
---

Design manifest1046debe9bb18bf6b8bbdacce463f8ab9bf886f439eac565518af7228337fac3 independent prospective mathematical/source PASS. No active literal Li ground overlap; prior radial nonwin and other ECP variants separate, no blind held cells. No candidate arithmetic before reservation.

Independent FULL exact proof PASS: [-0.196852840692,-0.196852840351] Ha width3.41e-10; precision-width PASS but unique FP32 NONWIN straddles exact midpoint. Both endpoints improved. [Proof](../research/certified-Li-ccECP-FP32-fine-Schur/README.md).
