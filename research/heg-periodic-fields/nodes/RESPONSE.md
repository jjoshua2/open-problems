# Amplitude response

After the first target walks, fit one amplitude update with 24 chains and screen with the other 40. Freeze the updates for 14/90 and 26/30 for independent target walks (48 chains, 2048 draws, seed 1020000 + 1000 N + rs). Compare against the nodal-only state at identical nodes, and against the starting state using the full old determinant energy at the current amplitude first, then the gradient cost of reverting only the amplitude.
