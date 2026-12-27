# POLY damping of the two-step polynomial branch

`pair_poly.cpp` is `../pair.cpp` with the polynomial (Lanczos) branch multiplied by the environment variable `POLY` (default 1):

    F = exp(a (-t u + s' v)) * (1 + (1 - a) * POLY * (-t u + s' (v + u^2)))

Same change as the Shastry-Sutherland Hill fix (`POLY` weights the polynomial branch). Build beside the copied Python modules:

    g++ -O3 -march=native -mprefer-vector-width=512 -ffast-math -fno-finite-math-only -fopenmp -shared -fPIC -o libpair.so pair_poly.cpp

`measure_poly.py state.npz samples_per_chain seed chains out.npy` is `measure2.py` plus the Hill tail index (k = sqrt(n) and k = 1%).
The sampling library used here lives outside the worktree at `/workspace/x_j1j2_highL_055_06/code_poly`, so the undamped `libpair.so` is unchanged.
