# The same state with plane-wave backflow

Adds one term to the state of the folder above: y_i += sum_G G sum_j (b_m + c_m z_i z_j) sin(G.r_ij) on the first 8 shells, 16 numbers. It carries the backflow beyond half the cell. Same tools as above; `t_fd.py` and `t_jax2.py` test it against finite differences and the verifier. `queueD.sh` and `queueG.sh` are the runs, `stage.py` builds the entry updates, `entries/<cell>/` holds the states.
