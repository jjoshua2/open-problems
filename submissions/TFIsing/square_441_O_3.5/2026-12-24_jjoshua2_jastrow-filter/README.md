# Jastrow state with learned filters on TFIsing/square_441_O_3.5

A positive state in the basis of the coupling, with s = +1 or -1 on the 441 sites:

    log psi(s) = 1/2 s.J.s + sum_R [ a.u_R + c.tanh(B u_R + b_R) ] + log 2cosh( m.s + sum_R d.tanh(t_R) )

t_R are 16 linear filters of the 7x7 spins around site R (cut off at the edges) and u_R = log cosh(t_R). J, b and m share the symmetry of the
square, and couplings beyond a distance of 2.9 depend on the displacement only. The file holds 14641 numbers, of which 3121 are independent.
The first part is even under a global flip and the last one lets the state describe both magnetised sectors at once.

It was optimised by stochastic reconfiguration with 4096 samples a step, starting from a smaller lattice and then from neighbouring fields. The last
stage took 300 steps with a damping of 1e-6 of the mean diagonal, solved in double precision. That small damping is what mattered most: on 11x11 it
lowered the variance about twentyfold against 1e-3, at the same number of parameters.

| | per site |
|---|---|
| this state | -3.6487332 +- 1.2e-07 |
| listed (full update: Lubasch, Cirac and Banuls) | -3.64873 |
| difference | -3.2e-06 |

The listed value is printed to five decimals per site. The difference is smaller than that rounding, so in physical terms the two agree.

## Measurement

Our own sampling, not the official verifier: two runs with different seeds, each with 1024 chains from random spins, 512 sweeps of single flips to forget the start,
then 131072 samples two sweeps apart. The runs give -1609.09133 +- 0.00003 and -1609.09139 +- 0.00003 in the total, with split R-hat
1.0000 and 1.0000. The error bar comes from the spread of the chain means, plus 5e-5 in the total for
single-precision rounding in our kernels, added in quadrature. The energy variance is 0.0001 in the total. Against the verifier's operator and
local-energy code in double precision, on 48 samples of each run, single local energies differ by up to 2e-04 and their mean by up to 2e-05 in the total. We did not run `op_verify.py score` at this size, because its sampler needs about 8e9 evaluations of
log psi and we only had four CPU cores. The same code on the open 4x4 lattice passes every gate of it. `log.txt` has the training log, both measurements and `logpsi-check`.

## AI involvement

Claude Code chose the instance, wrote the programs, ran them on a CPU and measured the state. jjoshua2 set the goal and approved the submission.
