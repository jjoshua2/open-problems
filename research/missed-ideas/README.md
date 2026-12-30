# Two small checks behind MISSED.md

Both need numpy only and measure no state.

- `filling.py` ranks the choices of plane waves in an open shell by exchange energy alone. For 27 electrons in bcc at rs 10 the best choice is 210.46 µHa per electron below the first eight waves in this script's own order. The [exact proof](../certified-heg3d-bcc27-momentum-star/README.md) finds 61.58 against another simple order and the same best choice.
- `harmonic.py` adds the zero-point energy of a finite bcc crystal to its Ewald energy, in µHa per electron, without the anharmonic part. A shift of -40.4 at rs 100, scaled as 1/rs², matches our 64-electron state there. It then gives -9441.0 at rs 80, where the state has -9441.76. Take a forecast as good to about 3.
