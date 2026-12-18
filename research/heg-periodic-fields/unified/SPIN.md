# Spin confirmation plan

Each model contains a 36-parameter SJB and 57 field coefficients from the spin projection with ridge 1e-5 and cap 6. The projection used the first 32 chains of each direct residual run. Cap 6 was chosen after examining several options on the other 96 chains. Freeze all six for fresh 128 × 1536 walks using seed 610000 + 100 r. Test gains versus B, free, and the same projection without spin. Use the actual spin local energy, paying the positive kinetic cost of each reverse move. Record both R-hats, compression and kinetic consistency even on failure. Separate 0.85 uniform stress has already failed for all six.

Exploratory transfer will interpolate projected coefficients from 30,60,90, comparing fixed target base against co-interpolation of the base pair and Fourier amplitudes in spacing units, always leaving target determinant/backflow fixed. The large low-radius error in the earlier interpolation motivated this comparison.
