# Full restored upper replay #360578 (credited Claude, user's own fork)
Pinned source hash d35d9b5c130f1721ed6f5d7835bf5fa7fe03931d verified from all 169097 bytes before in-memory execution. Head 906f429b23487b8564fe72928d05b01c01b4117c, repo jjoshua2/open-math-agents branch oma/physics-square-lattice-heisenberg-ground-state-energy-1. Official ID/path metadata and source documents/normalization/theorem review: 8a9a20827adbcb5b5966daa2a741a25a9e04d63d. Exact strict-trig wrapper with raw binary64 E,D observer: c7e590eac7148ccfa2ef01349b8433b883227ce3 (original strict wrapper 36bf228c5d6a53b157b04d8ddd5462367dfd6194). Observer only prints current frame e,d, no state/algorithm changes. Completed exit0 251.4s one core:
SOURCE 169097 d35d9b5c130f1721ed6f5d7835bf5fa7fe03931d
[   0.2 s] strip state: 6 rows, bonds [192, 192, 192, 192, 192, 192], isometries to 7.6e-15; stationary after 38 columns: 1.0e-11 < 2.6e-11
[   4.6 s] bonds off the edge rows: -2.343991213, error 1.5e-06
[ 100.1 s] seam t: strings for six columns, 150811 matrices so far
[ 103.7 s]   density of 6+6 spins: trace-1 -6.7e-16, imaginary part 4.8e-17, error 2.0e-08
[ 119.7 s]   density of 5+4 spins: trace-1 4.4e-16, imaginary part 2.2e-17, error 1.2e-08
[ 119.8 s]   density of 4+5 spins: trace-1 6.7e-16, imaginary part 2.5e-17, error 1.2e-08
[ 137.3 s]   density of 5+4 spins: trace-1 1.8e-15, imaginary part 2.4e-17, error 1.2e-08
[ 137.3 s]   density of 4+5 spins: trace-1 2.0e-15, imaginary part 2.2e-17, error 1.2e-08
[ 137.3 s] seam t: energy -3.333835079, error 5.7e-06, 214348 matrices
[ 218.4 s] seam b: strings for six columns, 150811 matrices so far
[ 221.0 s]   density of 6+6 spins: trace-1 2.7e-15, imaginary part 4.6e-17, error 2.0e-08
[ 237.2 s]   density of 5+4 spins: trace-1 4.2e-15, imaginary part 4.5e-17, error 1.2e-08
[ 237.2 s]   density of 4+5 spins: trace-1 4.0e-15, imaginary part 5.2e-17, error 1.2e-08
[ 251.4 s]   density of 5+4 spins: trace-1 3.1e-15, imaginary part 4.2e-17, error 1.2e-08
[ 251.4 s]   density of 4+5 spins: trace-1 3.3e-15, imaginary part 1.0e-16, error 1.2e-08
[ 251.4 s] seam b: energy -3.333803664, error 5.7e-06, 214348 matrices
EXACT_FLOAT_E -6021163930482505/9007199254740992 EXACT_FLOAT_D 3412340805407053/4722366482869645213696
[ 251.4 s] energy per site -0.668483483, error at most 7.2e-07
{"interval": ["-0.75", "-0.66848"]}
TRIG CERT 538 586597454344709/9007199254740992 1.0189671945836686e-16

Independent final arbitrary-size integer sum and upward rounding:
{
  "E": "-6021163930482505/9007199254740992",
  "D": "3412340805407053/4722366482869645213696",
  "sum": "-3156820582444006174387/4722366482869645213696",
  "ceiling9": "-668482760/1000000000",
  "rawCeiling9": "-2673931040/1000000000",
  "approx": -0.6684827604751459
}
The original claim −0.66848 S.S/site reproduced. Exact source bound e+d gives conservative rounded upper −0.668482760 S.S/site (raw −2.673931040) if recording the precise replay rather than claimed threshold. This is tiny outward-rounding refinement of same credited existing trial, not a new state or original discovery. The source assertion checks e+d ≤−0.66848; raw exact fractions newly extracted from actual source frame and exact JS rational sum. All analytic/rounding caveats in audit note remain, other than full log no longer missing. No public ref edits.