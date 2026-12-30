How the gate and the field were found. Working scripts with paths of the machine they ran on; they import `su2k.py`, `su2.py`, `cert.py` (../../search) and `meanfield.py`, `squeeze.py`, `mfloop.py` (../../shastry-sutherland/fit).

* `kg.py`: geometry, densities by spin paths, seam energy and the fit of the gate. `t1.py`: first fit on an older strip, with the comparison to five-spin gates.
* `lf.py`: the loop. New field, field compressed, strip grown from a seed, gate fitted. About 2.5 minutes a round with 400 multiplets on four cores.
* `kg2.py`, `t3.py`: a first layer of four-spin gates; the density of twelve edge spins is cut into two halves joined by about 30 to 140 channels.
* `h5.py`: strips of other widths. `gf.py`: a longer fit of the gate alone.
* `../parts/build.py` writes `run.py` from the parts.
