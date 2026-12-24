# Jastrow state with learned filters on TFIsing/square_256_P_3.05

A positive state in the basis of the coupling, with s = +1 or -1 on the 256 sites of the periodic lattice:

    log psi(s) = 1/2 s.J.s + sum_R [ a.u_R + c.tanh(B u_R + b) ] + log 2cosh( m sum_i s_i + sum_R d.tanh(t_R) )

t_R are 16 linear filters of the 7x7 spins around site R and u_R = log cosh(t_R). J depends on the displacement only, so the state has every
translation and 1150 parameters.

It was optimised by stochastic reconfiguration with 4096 samples a step for 300 steps, starting from the same state on 8x8. The damping is 1e-6 of the
mean diagonal, solved in double precision. On an open 11x11 lattice that small damping lowered the variance about twentyfold against 1e-3.

| | total energy | per site |
|---|---|---|
| this state | -829.34091 +- 0.00011 | -3.23961292 +- 4.3e-07 |
| listed (aCNN: Wang, Wu, He and Lu) | -829.32941 +- 0.00051 | -3.239568 +- 2e-06 |
| difference | -0.01150 | -4.5e-05 |

The difference is 22 combined standard errors.

## Measurement

`op_verify.py score` of the verifier v1.14.3, two seeds, 65536 samples each: -829.34095 +- 0.00016 and -829.34086 +- 0.00016. Both runs are qualified
and beat the listed value by the verifier's 3-sigma rule. Seed 1 has status `warn`: rhat (max split R-hat (bulk/folded, e_loc and log|psi|) = 1.0129); modes (high-log|psi| chains 0.023 at +1.14, weight 0.23). Seed 2 has status `warn`: rhat (max split R-hat (bulk/folded, e_loc and log|psi|) = 1.0148); modes (high-log|psi| chains 0.055 at +1.16, weight 0.561). The magnetisation moves slowly this close to the critical point.
The energy variance is 0.0013 in the total. Our own sampler (4096 chains that continue from the training) gives -829.34073 +- 0.00009.

Two things differ from a plain run:
- The verifier had the warm-up fix of quantum-many-body-leaderboard/verifier pull request 4. Without it, NetKet 3.22 runs only 16 of the warm-up sweeps. With it, each chain gets 256.
- To make the run affordable on a CPU, the state was loaded as a compiled library (`research/tfising-dmrg/fstate.cpp`, `--state c:fstate.so`). It computes the
  same function as `state_p.py` in single precision, and the two agree within 2e-6 in log psi (test in `log.txt`).

`log.txt` has the training log, both scores and that test.

## AI involvement

Claude Code chose the instance, wrote the programs, ran them on a CPU and measured the state. jjoshua2 set the goal and approved the submission.
