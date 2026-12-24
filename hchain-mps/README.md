# Hydrogen chains as matrix product states, scored by the QMBL verifier

Open chains of 16 to 102 hydrogen atoms in a minimal basis (STO-3G, STO-6G). DMRG gives a nearly exact state; the verifier takes it as a flax
function with its own local-energy kernel, because it doesn't read matrix product state files for hydrogen.

| file | what it does |
|---|---|
| `hchain_mps.py` | the entry: `build_model` (log psi) and `make_kernel` (local energy, contracted with the Hamiltonian as a matrix product operator) |
| `dmrg.py` | two-site DMRG in block2 with SU(2) symmetry, for the full Hamiltonian in the verifier's Loewdin orbitals |
| `cut.py` | lowers the bond dimension of a finished state and keeps at least one state in every charge and spin sector |
| `pack.py` | writes the parameter file from the DMRG state |
| `configs.py` | reference amplitudes for `op_verify.py logpsi-check`, contracted separately in numpy |
| `score_local.py`, `fastkernel.cpp` | how we ran the verifier on 4 CPU cores in half an hour to an hour and a half per run; what they change is listed at the top |
| `probe.py` | what a random start without warm-up hands the kernel in the first block |

Needs the verifier's `requirements.txt` and `requirements-chem.txt`, and `block2` for DMRG. Set `QMBL_VERIFIER` to a checkout of the verifier.

```bash
I=$QMBL_VERIFIER/instances/Hchain/chain_70_O_R2.8_sto6g.json
python dmrg.py $I d70 60,120,200,201
python cut.py $I d70 K201 48
python pack.py $I d70 E48 state.msgpack 1e-17 blocks.bin
python $QMBL_VERIFIER/op_verify.py score --instance-file $I --state hchain_mps.py:build_model \
  --kernel hchain_mps.py:make_kernel --params state.msgpack --seed 1 --out score.json
```

`finish.py`, `entries.json` and `packed/` publish the entries (jjoshua2 runs it).

Our own runs use the C++ version: build it as the top of `fastkernel.cpp` says, then `FASTKERNEL=blocks.bin python score_local.py $QMBL_VERIFIER score ...` with
the arguments above. `--second` takes the verifier's second sampler, `NO_WARMUP_FIX=1` samples as the released verifier does.

Three things that cost us time:

- A random starting state traps DMRG near the mean-field energy from 70 atoms on. Starting with one electron per site fixes it.
- The operator must be compressed to about 1e-17 (block2's `cutoff`). At 1e-10 the local energies are off by 3e-5 hartree, and the verifier rejects them.
- A plain truncated state is exactly zero on some configurations a random start visits. The verifier's first block then holds an energy that isn't
  finite, and the entry fails. `cut.py` avoids that.

Apache-2.0.
