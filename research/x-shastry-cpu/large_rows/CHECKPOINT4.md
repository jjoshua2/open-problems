# Checkpoint 4, 2026-12-27 01:47 ET

Evidence: our own sampling (reweighted scans and reweighted Jastrow grids). No new verifier run. Working directory outside the branch: /workspace/x_shastry_cpu/big/hub144.

The queued jobs were left alone: square_144_P_J0.7_Jd1 POLY=0.5 (PID 3310090, run_rs24.sh) and square_256_P_J0.7_Jd1 POLY=0.3 (PID 4123968, run_rs26.sh). Both are still waiting on /tmp/op_verify.lock.

## Hosts used

- square_256_P_J0.8_Jd1, 16x16 periodic: fit16_08.npz, finished 400 steps, measured host -0.441176(184). Scan host -0.441000(115).
- square_324_P_J0.8_Jd1, 18x18 periodic: snapshot snap_324.npz at step 290 (it=289), scan host -0.439832(120). Fit still running, step 340 training average -0.43986 (PID 3695222).
- square_400_O_J0.8_Jd1, 20x20 open: snapshot snap_400.npz at step 140 (it=139), scan host -0.430914(299). Fit still running, step 170 training average -0.43087 (PID 3695223).
- ckptsnap2.py PID 3891891 still snapshotting.

## Second-order factor scans (reweighted, POLY = 1)

| row | listed | host | first order | second order | gap to listed |
|---|---|---|---|---|---|
| square_256_P_J0.8_Jd1 | -0.448881 | -0.441000(115) | -0.445190(281) | -0.446354(219) | +0.002527 above |
| square_324_P_J0.8_Jd1 | -0.448859 | -0.439832(120) | -0.444751(237) | -0.446693(231) | +0.002166 above |
| square_400_O_J0.8_Jd1 | -0.442928 | -0.430914(299) | -0.437239(347) | -0.438991(478) | +0.003937 above |

Earlier snapshots: 16x16 step 259 second order -0.446911(164); 18x18 step 129 -0.445471(265). Finishing the 16x16 fit did not close the gap.

The 18x18 table has rare very low local energies (minimum -1.29 per site, median -0.44696), so the plain sample mean -0.449647 is not the variational estimate. The reweighted value is -0.446693.

## POLY reweighting of the same tables (polyrew.py)

| row | POLY 1.0 | POLY 0.5 | POLY 0.4 | POLY 0.3 |
|---|---|---|---|---|
| 16x16 | -0.446098(212) | -0.444923(253) | -0.444594(261) | -0.444233(268) |
| 18x18 | -0.446502(279) | -0.442529(703) | -0.441470(781) | -0.440441(852) |
| 20x20 open | -0.438900(476) | -0.436914(511) | -0.436138(537) | -0.435298(556) |

Lowering POLY raises the energy on all three J = 0.8 rows. POLY = 1 is the best of the four.

Direct sampling of POLY = 0.3, 0.4, 0.5 and 1.0, seeds 11 and 22, was started and is still running (nice 19, about 40 MB RSS each). Logs: /workspace/x_shastry_cpu/big/hub144/d16_*, d18_*, d20o_*. No direct energy or Hill index yet, because the box load is about 40.

| group | python PIDs |
|---|---|
| 16x16 | 174072 174084 174087 174078 174075 174082 174091 174077 |
| 18x18 | 192813 192805 192806 192818 192801 192807 192808 192810 |
| 20x20 open | 252866 252885 252871 252870 252882 252881 252878 252868 |

## Long-range spin Jastrow on the 16x16 J = 0.8 Neel host

Psi = psi_host * exp(sum_{i<j} v_{d(i,j)} s_i s_j), shells by displacement. Samples from |psi_host|^2, variational energy reweighted by the squared Jastrow (sjgrid16.log). The host itself is -0.440978(283).

| coupling | reweighted E/site | ESS |
|---|---|---|
| nearest neighbour -0.01 | -0.441164(314) | 0.75 |
| nearest neighbour +0.01 | -0.439334(319) | 0.75 |
| nearest neighbour -0.02 | -0.440237(444) | 0.35 |
| diagonal (1,1) +0.015 | -0.440917(539) | 0.32 |
| axial distance 2 +0.015 | -0.441651(495) | 0.31 |
| nn +0.01 and diagonal +0.01 | -0.441142(363) | 0.92 |
| nn +0.01 and diagonal +0.02 | -0.441183(540) | 0.41 |

The best grid point, axial distance 2 at +0.015, is -0.441651(495), only 0.0007 below the host and within about 1.2 SE. Nothing approaches the listed -0.448881, which is 0.0072 below the host. Larger couplings lose energy and collapse the effective sample size.

An unweighted average of the dressed local energy over host samples falls to about -0.51 for |v| = 0.1 (sjprobe.log), but that average is not the variational energy. The reweighted values show the Jastrow does not help. A stochastic-reconfiguration fit over all shells (sj16.log) drove the weights onto one sample (ESS 0.001) and is not usable.

## Remaining rows

Open upstream PRs touching Shastry-Sutherland: #154 (square_256_P_J0.7_Jd1, yiannosste) and #244 (square_256_P_J0.7_Jd1, second-order factor). No open PR on the J = 0.8 rows.

| row | listed variational | earlier result of this route | status |
|---|---|---|---|
| square_100_P_J0.8_Jd1 | -0.449342 (extrapolated best -0.449470) | direct POLY=0.5 -0.445707(154), -0.445854(174) | above listed |
| square_144_P_J0.8_Jd1 | -0.449078 (extrapolated best -0.449330) | reweighted -0.446844(192); direct spoiled by outliers | above listed |
| square_196_P_J0.8_Jd1 | -0.448929 (extrapolated best -0.449720) | reweighted -0.446851(207) | above listed |
| square_36_P_J0.* | exact diagonalisation, e.g. J=0.8 -0.451753 | not run | cannot be beaten by a variational state |
| square_64_P_J0.8_Jd1 | -0.449829 | skipped, reserved by X-effort-trial | skipped |

No J = 0.8 row beats its listed energy. Nothing new was packaged or queued.
