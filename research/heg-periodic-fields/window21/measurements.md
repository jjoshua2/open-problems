# Measurement ledger for the 21-electron square

Each energy and difference uses µHa per electron. All entries below are local. Keep the warnings in the linked cards, including any failed numerical check. The [full verifier pairs](README.md) have their own gate results.

## Fresh native trajectories

D is ordinary sampling, G uses the squared-gradient guide with inverse weights. HMC with six jittered leapfrog steps and a plain proposal uses uniform and perturbed grid starts. Crowd runs instead use four start types and Metropolis sweeps. Crowd and stress rows are diagnostics only. Burn and retained counts are per chain. The balance is kinetic minus gradient form. Its direct-law variance can diverge at nodes. Use the guide to judge significance. Tau is the energy influence autocorrelation time. ESS fraction and maximum relative weight refer to importance weights, independent of the time correction. The linked rows include time and start splits, variance, blocked errors and chain sums.

| Direct card | Law | Seed | Chains | Burn | Kept | E ± SE | Balance ± SE | Tau | ESS fraction | Max weight | Time s | Flags |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| [pilot0](data/pilot0.json) | D | 21030000 | 24 | 128 | 128 | -32063.085 ± 0.931 | -40.334 ± 51.903 | 1.82 | 1.0 | 1.0 | 6.3 | — |
| [pilot1](data/pilot1.json) | G | 21030001 | 24 | 128 | 128 | -32063.553 ± 0.678 | 14.815 ± 40.954 | 1.5 | 0.9666 | 1.693 | 6.2 | — |
| [carry0](data/carry0.json) | D | 21030010 | 32 | 512 | 512 | -31478.512 ± 8.465 | 31.033 ± 14.373 | 1.96 | 1.0 | 1.0 | 31.0 | — |
| [carry1](data/carry1.json) | G | 21030011 | 32 | 512 | 512 | -31480.712 ± 8.557 | 5.790 ± 13.632 | 2.08 | 0.9546 | 1.61 | 31.5 | — |
| [parent0](data/parent0.json) | D | 21030100 | 64 | 1024 | 1024 | -32062.116 ± 0.180 | 18.892 ± 10.003 | 1.71 | 1.0 | 1.0 | 115.0 | — |
| [parent1](data/parent1.json) | G | 21030101 | 64 | 1024 | 1024 | -32062.246 ± 0.187 | 5.968 ± 9.367 | 1.74 | 0.9674 | 1.908 | 120.6 | — |
| [parent2](data/parent2.json) | D | 21030102 | 64 | 1024 | 1024 | -32062.075 ± 0.198 | -20.093 ± 16.628 | 1.72 | 1.0 | 1.0 | 120.8 | — |
| [parent3](data/parent3.json) | G | 21030103 | 64 | 1024 | 1024 | -32062.461 ± 0.214 | 8.083 ± 9.685 | 1.8 | 0.9676 | 1.839 | 121.5 | — |
| [parent4](data/parent4.json) | D | 21030104 | 64 | 1024 | 1024 | -32062.513 ± 0.216 | 1.048 ± 9.956 | 1.8 | 1.0 | 1.0 | 117.5 | — |
| [parent5](data/parent5.json) | G | 21030105 | 64 | 1024 | 1024 | -32062.089 ± 0.201 | -8.107 ± 8.931 | 1.7 | 0.9676 | 1.751 | 121.0 | — |
| [parent6](data/parent6.json) | D | 21030106 | 64 | 1024 | 1024 | -32062.380 ± 0.181 | -4.752 ± 15.038 | 1.84 | 1.0 | 1.0 | 116.4 | — |
| [mixNew0](data/mixNew0.json) | D | 21033000 | 64 | 1024 | 1024 | -32062.761 ± 0.213 | 0.111 ± 11.744 | 1.93 | 1.0 | 1.0 | 169.3 | — |
| [mixNew1](data/mixNew1.json) | G | 21033001 | 64 | 1024 | 1024 | -32062.743 ± 0.164 | 21.191 ± 8.923 | 1.67 | 0.9666 | 1.759 | 180.2 | — |
| [roundsdraw2](data/roundsdraw2.json) | D | 21100002 | 64 | 2048 | 2048 | -32062.663 ± 0.172 | 10.496 ± 8.190 | 1.87 | 1.0 | 1.0 | 231.7 | — |
| [roundsdraw3](data/roundsdraw3.json) | G | 21100003 | 64 | 2048 | 2048 | -32062.600 ± 0.106 | 0.181 ± 7.261 | 1.85 | 0.9672 | 1.765 | 232.8 | — |
| [refitdraw0](data/refitdraw0.json) | D | 21100100 | 64 | 1024 | 1024 | -32062.714 ± 0.174 | -16.647 ± 12.898 | 1.63 | 1.0 | 1.0 | 119.1 | — |
| [refitdraw1](data/refitdraw1.json) | G | 21100101 | 64 | 1024 | 1024 | -32062.692 ± 0.180 | 9.877 ± 11.992 | 1.74 | 0.968 | 1.741 | 119.9 | — |
| [refitdraw2](data/refitdraw2.json) | D | 21100102 | 64 | 2048 | 2048 | -32062.473 ± 0.135 | 0.980 ± 6.875 | 1.77 | 1.0 | 1.0 | 230.9 | — |
| [refitdraw3](data/refitdraw3.json) | G | 21100103 | 64 | 2048 | 2048 | -32062.682 ± 0.130 | -1.737 ± 7.791 | 1.71 | 0.9679 | 1.782 | 230.3 | — |
| [stardraw0](data/stardraw0.json) | D | 21100200 | 64 | 1024 | 1024 | -32063.009 ± 0.237 | -18.778 ± 14.485 | 1.69 | 1.0 | 1.0 | 132.6 | — |
| [stardraw1](data/stardraw1.json) | G | 21100201 | 64 | 1024 | 1024 | -32062.701 ± 0.173 | 15.715 ± 8.774 | 1.72 | 0.9682 | 1.804 | 136.3 | — |
| [stardraw2](data/stardraw2.json) | D | 21100202 | 64 | 2048 | 2048 | -32062.935 ± 0.137 | 7.442 ± 8.590 | 1.78 | 1.0 | 1.0 | 253.6 | — |
| [stardraw3](data/stardraw3.json) | G | 21100203 | 64 | 2048 | 2048 | -32062.651 ± 0.126 | 0.989 ± 5.791 | 1.74 | 0.9674 | 1.794 | 260.2 | — |
| [stardraw4](data/stardraw4.json) | D | 21100204 | 64 | 2048 | 2048 | -32062.892 ± 0.126 | -0.382 ± 8.337 | 1.67 | 1.0 | 1.0 | 268.3 | — |
| [stardraw5](data/stardraw5.json) | G | 21100205 | 64 | 2048 | 2048 | -32062.805 ± 0.124 | -3.133 ± 7.590 | 1.73 | 0.9676 | 1.851 | 270.4 | — |
| [finedraw0](data/finedraw0.json) | D | 21100300 | 64 | 1024 | 1024 | -32062.540 ± 0.496 | 16.174 ± 11.523 | 1.42 | 1.0 | 1.0 | 141.8 | — |
| [finedraw1](data/finedraw1.json) | G | 21100301 | 64 | 1024 | 1024 | -32062.429 ± 0.221 | -0.276 ± 9.486 | 1.79 | 0.9685 | 1.762 | 140.2 | — |
| [togetherdraw0](data/togetherdraw0.json) | D | 21100400 | 64 | 1024 | 1024 | -32062.786 ± 0.488 | 15.132 ± 11.197 | 1.56 | 1.0 | 1.0 | 155.3 | ['T', 'start', [31.933345346202714, 9.746202453992069]], ['B', 'start', [66.97837232492597, 20.910129553234228]], ['V', 'start', [-30.509412453706318, 9.814443214620033]] |
| [togetherdraw1](data/togetherdraw1.json) | G | 21100401 | 64 | 1024 | 1024 | -32062.074 ± 0.270 | 5.768 ± 10.892 | 1.71 | 0.967 | 1.709 | 157.5 | — |
| [refit2draw0](data/refit2draw0.json) | D | 21100700 | 64 | 1024 | 1024 | -32062.261 ± 0.216 | -18.601 ± 15.327 | 1.9 | 1.0 | 1.0 | 120.2 | — |
| [refit2draw1](data/refit2draw1.json) | G | 21100701 | 64 | 1024 | 1024 | -32062.790 ± 0.162 | 6.707 ± 9.389 | 1.76 | 0.9675 | 1.72 | 118.1 | — |
| [annulardraw0](data/annulardraw0.json) | D | 21101000 | 64 | 1024 | 1024 | -32062.069 ± 0.285 | -6.698 ± 10.725 | 1.5 | 1.0 | 1.0 | 157.9 | — |
| [annulardraw1](data/annulardraw1.json) | G | 21101001 | 64 | 1024 | 1024 | -32062.922 ± 0.254 | -20.523 ± 10.536 | 1.68 | 0.9666 | 1.717 | 161.1 | — |
| [restraineddraw0](data/restraineddraw0.json) | D | 21101200 | 64 | 1024 | 1024 | -32062.749 ± 0.190 | 18.691 ± 10.519 | 1.73 | 1.0 | 1.0 | 142.2 | — |
| [restraineddraw1](data/restraineddraw1.json) | G | 21101201 | 64 | 1024 | 1024 | -32062.664 ± 0.161 | 3.152 ± 9.637 | 1.71 | 0.9683 | 1.722 | 141.2 | — |
| [restrained2draw0](data/restrained2draw0.json) | D | 21101300 | 64 | 1024 | 1024 | -32062.934 ± 0.199 | -17.043 ± 12.528 | 1.72 | 1.0 | 1.0 | 133.2 | — |
| [restrained2draw1](data/restrained2draw1.json) | G | 21101301 | 64 | 1024 | 1024 | -32062.473 ± 0.165 | -8.443 ± 8.835 | 1.77 | 0.9677 | 1.694 | 132.4 | — |
| [regulardraw0](data/regulardraw0.json) | D | 21101400 | 64 | 1024 | 1024 | -32062.863 ± 0.213 | -30.581 ± 25.833 | 1.67 | 1.0 | 1.0 | 152.2 | — |
| [regulardraw1](data/regulardraw1.json) | G | 21101401 | 64 | 1024 | 1024 | -32063.067 ± 0.188 | 17.975 ± 10.143 | 2.06 | 0.9677 | 1.766 | 153.3 | — |
| [regulardraw2](data/regulardraw2.json) | D | 21101402 | 64 | 2048 | 2048 | -32062.724 ± 0.139 | -24.637 ± 17.505 | 1.83 | 1.0 | 1.0 | 314.0 | — |
| [regulardraw3](data/regulardraw3.json) | G | 21101403 | 64 | 2048 | 2048 | -32062.773 ± 0.098 | -9.533 ± 6.430 | 1.8 | 0.9677 | 1.759 | 313.5 | — |
| [regular2draw0](data/regular2draw0.json) | D | 21101500 | 64 | 1024 | 1024 | -32062.502 ± 0.195 | 8.421 ± 11.034 | 1.86 | 1.0 | 1.0 | 161.1 | — |
| [regular2draw1](data/regular2draw1.json) | G | 21101501 | 64 | 1024 | 1024 | -32062.979 ± 0.165 | -10.148 ± 12.430 | 1.77 | 0.9675 | 1.728 | 158.1 | — |
| [starcrowd](data/starcrowd.json) | D | 21990001 | 96 | 2048 | 1024 | -32062.248 ± 0.278 | 2.812 ± 21.675 | 5.97 | 1.0 | 1.0 | 150.8 | — |
| [roundscrowd](data/roundscrowd.json) | D | 21990002 | 96 | 2048 | 1024 | -32062.374 ± 0.305 | 13.927 ± 19.653 | 6.48 | 1.0 | 1.0 | 123.1 | — |
| [starQstress0](data/starQstress0.json) | D | 21990100 | 64 | 1024 | 1024 | -32062.417 ± 0.178 | -0.945 ± 9.355 | 1.75 | 1.0 | 1.0 | 158.2 | ['T', 'start', [-27.393339219324844, 8.235855222776744]], ['B', 'start', [-58.99773165967392, 17.307536410584238]], ['V', 'start', [27.204482930472295, 8.22204881594115]] |
| [starHdraw0](data/starHdraw0.json) | D | 21990110 | 64 | 1024 | 1024 | -32062.647 ± 0.189 | 28.332 ± 11.597 | 1.8 | 1.0 | 1.0 | 159.2 | — |
| [starTdraw0](data/starTdraw0.json) | D | 21990120 | 64 | 1024 | 1024 | -32063.129 ± 0.236 | 0.524 ± 12.050 | 2.11 | 1.0 | 1.0 | 160.5 | — |
| [starUdraw0](data/starUdraw0.json) | D | 21990130 | 64 | 1024 | 1024 | -32061.238 ± 0.411 | -2.377 ± 12.356 | 2.22 | 1.0 | 1.0 | 159.2 | — |
| [starMstress0](data/starMstress0.json) | D | 21990140 | 64 | 1024 | 1024 | -32060.318 ± 0.423 | -21.902 ± 12.643 | 1.96 | 1.0 | 1.0 | 154.5 | — |
| [starFinedraw0](data/starFinedraw0.json) | D | 21990810 | 64 | 1024 | 1024 | -32062.936 ± 0.112 | -7.663 ± 12.999 | 1.73 | 1.0 | 1.0 | 159.1 | — |
| [starFinedraw4](data/starFinedraw4.json) | D | 21990814 | 64 | 2048 | 2048 | -32062.856 ± 0.090 | 5.207 ± 7.700 | 1.81 | 1.0 | 1.0 | 308.3 | — |
| [starFinedraw5](data/starFinedraw5.json) | G | 21990815 | 64 | 2048 | 2048 | -32063.098 ± 0.082 | 4.481 ± 7.895 | 1.7 | 0.9678 | 1.798 | 324.2 | — |

53 banks, 3,312 chains, 4,102,144 retained configurations including diagnostics. The comparisons below reuse them.

## Signed bridge tests

A positive difference favors the second state. The raw bridge column precedes subtraction of the signed Hermitian cross term. SEs delete entire chains with normalization refitted. Start and time columns are differences of signed estimates. This table gives no independent repetitions for analyses of the same draws.

| Bridge card | A | B | Raw bridge ± SE | Signed ± SE | Max block SE | Start split | Time split | Seconds |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| [ablateH0angle](data/ablateH0angle.json) | stardraw0 | starHdraw0 | 0.079 ± 0.117 | 0.121 ± 0.024 | 0.0246 | 0.051 ± 0.048 | -0.027 ± 0.047 | 130.4 |
| [ablateT0angle](data/ablateT0angle.json) | stardraw0 | starTdraw0 | 0.454 ± 0.157 | 0.169 ± 0.032 | 0.034 | 0.017 ± 0.065 | -0.050 ± 0.062 | 126.1 |
| [ablateU0angle](data/ablateU0angle.json) | stardraw0 | starUdraw0 | -1.701 ± 0.241 | -1.865 ± 0.041 | 0.0416 | -0.012 ± 0.082 | 0.028 ± 0.083 | 122.3 |
| [curve0angle](data/curve0angle.json) | stardraw0 | starFinedraw0 | 0.451 ± 0.118 | 0.298 ± 0.028 | 0.0278 | 0.026 ± 0.056 | -0.093 ± 0.055 | 127.4 |
| [curve4angle](data/curve4angle.json) | stardraw4 | starFinedraw4 | 0.275 ± 0.065 | 0.295 ± 0.013 | 0.0132 | -0.008 ± 0.026 | 0.042 ± 0.026 | 259.9 |
| [curve5angle](data/curve5angle.json) | stardraw5 | starFinedraw5 | 0.225 ± 0.067 | 0.279 ± 0.005 | 0.0053 | -0.007 ± 0.011 | 0.009 ± 0.010 | 257.4 |
| [curveOld0angle](data/curveOld0angle.json) | restraineddraw0 | starFinedraw0 | 0.379 ± 0.099 | 0.265 ± 0.011 | 0.0122 | 0.010 ± 0.023 | -0.006 ± 0.025 | 128.2 |
| [longAll2angle](data/longAll2angle.json) | roundsdraw2 | regulardraw2 | 0.261 ± 0.126 | 0.437 ± 0.030 | 0.0313 | -0.007 ± 0.061 | -0.011 ± 0.064 | 244.7 |
| [longAll3angle](data/longAll3angle.json) | roundsdraw3 | regulardraw3 | 0.267 ± 0.083 | 0.428 ± 0.010 | 0.012 | 0.017 ± 0.020 | -0.013 ± 0.024 | 248.5 |
| [longControl2angle](data/longControl2angle.json) | refitdraw2 | stardraw2 | 0.085 ± 0.030 | 0.055 ± 0.006 | 0.0059 | -0.012 ± 0.012 | 0.005 ± 0.012 | 215.9 |
| [longControl3angle](data/longControl3angle.json) | refitdraw3 | stardraw3 | 0.038 ± 0.028 | 0.063 ± 0.004 | 0.0038 | 0.012 ± 0.008 | 0.002 ± 0.007 | 219.6 |
| [longRegular2angle](data/longRegular2angle.json) | stardraw2 | regulardraw2 | -0.023 ± 0.109 | 0.207 ± 0.029 | 0.0301 | -0.054 ± 0.058 | 0.025 ± 0.059 | 252.1 |
| [longRegular3angle](data/longRegular3angle.json) | stardraw3 | regulardraw3 | 0.075 ± 0.085 | 0.170 ± 0.010 | 0.0108 | -0.012 ± 0.020 | 0.005 ± 0.022 | 252.6 |
| [longStar2angle](data/longStar2angle.json) | roundsdraw2 | stardraw2 | 0.150 ± 0.065 | 0.257 ± 0.019 | 0.0196 | 0.047 ± 0.039 | 0.046 ± 0.040 | 225.2 |
| [longStar3angle](data/longStar3angle.json) | roundsdraw3 | stardraw3 | 0.269 ± 0.047 | 0.261 ± 0.009 | 0.0097 | 0.018 ± 0.018 | -0.013 ± 0.020 | 207.9 |
| [refitfinebr0angle](data/refitfinebr0angle.json) | refitdraw0 | finedraw0 | -0.356 ± 0.411 | -0.316 ± 0.278 | 0.2825 | -0.483 ± 0.557 | -0.509 ± 0.569 | 120.5 |
| [refitfinebr1angle](data/refitfinebr1angle.json) | refitdraw1 | finedraw1 | 0.107 ± 0.176 | -0.137 ± 0.056 | 0.0591 | 0.152 ± 0.113 | -0.146 ± 0.119 | 121.2 |
| [refitstarbr0angle](data/refitstarbr0angle.json) | refitdraw0 | stardraw0 | 0.050 ± 0.043 | 0.095 ± 0.025 | 0.0248 | 0.055 ± 0.051 | -0.079 ± 0.048 | 109.4 |
| [refitstarbr1angle](data/refitstarbr1angle.json) | refitdraw1 | stardraw1 | 0.043 ± 0.044 | 0.065 ± 0.006 | 0.0055 | -0.009 ± 0.011 | 0.014 ± 0.010 | 110.7 |
| [refittogetherbr0angle](data/refittogetherbr0angle.json) | refitdraw0 | togetherdraw0 | -0.004 ± 0.232 | -0.216 ± 0.149 | 0.1537 | 0.455 ± 0.299 | 0.409 ± 0.316 | 122.9 |
| [refittogetherbr1angle](data/refittogetherbr1angle.json) | refitdraw1 | togetherdraw1 | -0.293 ± 0.183 | -0.490 ± 0.153 | 0.1637 | 0.522 ± 0.304 | -0.050 ± 0.323 | 116.7 |
| [repShort0angle](data/repShort0angle.json) | restrained2draw0 | regular2draw0 | -0.073 ± 0.125 | 0.208 ± 0.013 | 0.0126 | 0.001 ± 0.025 | 0.003 ± 0.023 | 127.0 |
| [repShort1angle](data/repShort1angle.json) | restrained2draw1 | regular2draw1 | 0.133 ± 0.107 | 0.220 ± 0.010 | 0.01 | -0.003 ± 0.021 | 0.002 ± 0.019 | 131.1 |
| [roundsrefitbr0angle](data/roundsrefitbr0angle.json) | parent6 | refitdraw0 | 0.281 ± 0.087 | 0.183 ± 0.025 | 0.0252 | -0.023 ± 0.049 | -0.004 ± 0.051 | 113.8 |
| [roundsrefitbr1angle](data/roundsrefitbr1angle.json) | parent5 | refitdraw1 | 0.204 ± 0.080 | 0.170 ± 0.014 | 0.014 | 0.009 ± 0.028 | -0.029 ± 0.028 | 108.2 |
| [roundsstarbr0angle](data/roundsstarbr0angle.json) | parent6 | stardraw0 | 0.233 ± 0.094 | 0.249 ± 0.029 | 0.0303 | 0.015 ± 0.057 | -0.010 ± 0.063 | 108.0 |
| [roundsstarbr1angle](data/roundsstarbr1angle.json) | parent5 | stardraw1 | 0.284 ± 0.076 | 0.252 ± 0.012 | 0.0118 | -0.024 ± 0.024 | -0.013 ± 0.024 | 111.1 |
| [starannularbr0angle](data/starannularbr0angle.json) | stardraw0 | annulardraw0 | -0.142 ± 0.230 | 0.038 ± 0.053 | 0.0519 | -0.078 ± 0.106 | -0.102 ± 0.077 | 129.5 |
| [starannularbr1angle](data/starannularbr1angle.json) | stardraw1 | annulardraw1 | -0.055 ± 0.164 | -0.009 ± 0.034 | 0.0331 | 0.036 ± 0.069 | -0.036 ± 0.057 | 125.0 |
| [starregularbr0angle](data/starregularbr0angle.json) | stardraw0 | regulardraw0 | 0.226 ± 0.176 | 0.209 ± 0.039 | 0.0412 | 0.002 ± 0.079 | -0.089 ± 0.073 | 124.8 |
| [starregularbr1angle](data/starregularbr1angle.json) | stardraw1 | regulardraw1 | 0.214 ± 0.117 | 0.174 ± 0.013 | 0.0133 | -0.018 ± 0.025 | -0.022 ± 0.026 | 123.2 |
| [starrestrainedbr0angle](data/starrestrainedbr0angle.json) | stardraw0 | restraineddraw0 | -0.029 ± 0.034 | -0.003 ± 0.005 | 0.0054 | -0.009 ± 0.010 | 0.004 ± 0.010 | 113.6 |
| [starrestrainedbr1angle](data/starrestrainedbr1angle.json) | stardraw1 | restraineddraw1 | 0.031 ± 0.029 | 0.006 ± 0.005 | 0.0047 | 0.012 ± 0.009 | 0.006 ± 0.009 | 111.1 |

## Optimizations and fixed inputs

Each Newton fit completed 60 updates with 2,048 walkers. No rows in this section estimate a final energy. The angular fit uses [its own archive](angular.md). The first finite-difference screen required gradient error below .0001 and kinetic error below .05. The next two columns give maximum kinetic discrepancies on 19 pilot points against packaged log-Hessian AD and a separate signed or shifted contraction. Their target was below .0001. The independent build stress test includes 48 off-law inputs and 16 direct samples. See [verification](verification.md) and [derivatives](pole.md).

| State | Fit | Seed | Native FD | Log Hessian | Signed AD | Shifted AD | Build stress |
| --- | --- | --- | --- | --- | --- | --- | --- |
| annular | [annulartrain](data/annulartrain.json) | 21032009 | [pass 0.0218](data/annularcheck.json) | [1.81e-06](data/annularjax.json) | [5.45e-07](data/annularsigned.json) | — | — |
| fine | [finetrain](data/finetrain.json) | 21032002 | [pass 0.00217](data/finecheck.json) | [3.71e-07](data/finejax.json) | [4.7e-07](data/finesigned.json) | — | — |
| mix | — | — | [pass 0.000739](data/mixcheck.json) | — | — | — | — |
| refit2 | [refit2train](data/refit2train.json) | 21032006 | [pass 0.00567](data/refit2check.json) | [1.89e-05](data/refit2jax.json) | [1.46e-05](data/refit2signed.json) | — | — |
| refit | [refittrain](data/refittrain.json) | 21032000 | [miss 0.0505](data/refitcheck.json) | [1.81e-05](data/refitjax.json) | [9.93e-06](data/refitsigned.json) | — | [0.000176](data/refitbuild.json) |
| regular2 | [regular2train](data/regular2train.json) | 21032014 | [pass 0.0141](data/regular2check.json) | [5e-07](data/regular2jax.json) | [5.39e-07](data/regular2signed.json) | [2.88e-07](data/regular2pole.json) | [4.62](data/regular2build.json) |
| regular | [regulartrain](data/regulartrain.json) | 21032013 | [pass 0.0165](data/regularcheck.json) | [6.14e-07](data/regularjax.json) | [1.42e-06](data/regularsigned.json) | [1.18e-06](data/regularpole.json) | [0.0338](data/regularbuild.json) |
| restrained2 | [restrained2train](data/restrained2train.json) | 21032012 | [miss 0.117](data/restrained2check.json) | [9.64e-05](data/restrained2jax.json) | [1.45e-05](data/restrained2signed.json) | — | — |
| restrained | [restrainedtrain](data/restrainedtrain.json) | 21032011 | [pass 0.0204](data/restrainedcheck.json) | [1.06e-05](data/restrainedjax.json) | [3.77e-06](data/restrainedsigned.json) | — | [0.00393](data/restrainedbuild.json) |
| rounds | [optimization](data/optimization.json) | 21030 | [pass 0.000696](data/roundscheck.json) | [3.76e-08](data/roundsjax.json) | — | — | [0.00189](data/roundsbuild.json) |
| star2 | [star2train](data/star2train.json) | 21032005 | [miss 0.294](data/star2check.json) | [0.0051](data/star2jax.json) | [0.000214](data/star2signed.json) | [0.000205](data/star2pole.json) | — |
| starCoarse | [starCoarsetrain](data/starCoarsetrain.json) | 21990701 | [pass 0.0314](data/starCoarsecheck.json) | [0.00803](data/starCoarsejax.json) | — | [0.000292](data/starCoarsepole.json) | [0.0465](data/starCoarsebuild.json) |
| starFine | [starFinetrain](data/starFinetrain.json) | 21990702 | [pass 0.0086](data/starFinecheck.json) | [1.51e-06](data/starFinejax.json) | — | [5.05e-07](data/starFinepole.json) | [0.906](data/starFinebuild.json) |
| starH | — | — | [pass 0.0219](data/starHcheck.json) | [0.000182](data/starHjax.json) | — | [2.16e-05](data/starHpole.json) | — |
| starM | — | — | [miss 1.55](data/starMcheck.json) | [0.0709](data/starMjax.json) | — | [0.000902](data/starMpole.json) | — |
| starQ | — | — | [miss 1.55](data/starQcheck.json) | [0.0709](data/starQjax.json) | — | [0.000904](data/starQpole.json) | — |
| starT | — | — | [pass 0.00702](data/starTcheck.json) | [1.5e-05](data/starTjax.json) | — | — | — |
| starU | — | — | [miss 0.204](data/starUcheck.json) | [0.000367](data/starUjax.json) | — | [3.81e-05](data/starUpole.json) | — |
| star | [startrain](data/startrain.json) | 21032001 | [pass 0.022](data/starcheck.json) | [0.000296](data/starjax.json) | [6.39e-05](data/starsigned.json) | [2.4e-05](data/starpole.json) | [0.156](data/starbuild.json) |
| together | [togethertrain](data/togethertrain.json) | 21032003 | [pass 0.00358](data/togethercheck.json) | [3.93e-07](data/togetherjax.json) | [3.61e-07](data/togethersigned.json) | — | — |
