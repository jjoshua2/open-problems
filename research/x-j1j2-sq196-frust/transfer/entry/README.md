# Square 196 verification package

Freeze [state.py](state.py), [state.npz](state.npz), [instance.json](instance.json) and [ref-57013.npz](ref-57013.npz) together. The state keeps the original .80/.64 polynomial, changing only its evaluation at ill-conditioned hosts. [nodes.npz](nodes.npz) is a separate high-condition-number regression test. [attempt](attempt) contains the local attempt and [why it was stopped](attempt/OUTCOME.md). No valid upstream scorecard was produced.

## Square 196 CPU preflight

[Separate implementation](square.cpp) · [Parity](c-parity.json) · [Timing](c-timing.json) · [Isolated controls](c-ref-57013.json) · [Isolated near-node checks](c-nodes.json)

The optimized square 196 CPU host reached 19,089 configurations/s directly (19.0× the archived JAX batch rate) and 17,890/s with the verifier's process isolation. At that isolated rate the first sampler projects to about 4.19 h for production, padded energy batches and even the short warm-up, excluding sampler overhead and checks. A real 4,096-sweep warm-up alone projects to 51.1 h. These are timing estimates on fixed inputs. The machine has nine visible AMD EPYC CPU threads. The new measurement used the same 4,096 configurations as the earlier [JAX timing](final-rates.log). The direct figure is the median of five batches and the isolated figure is total rows divided by time over twelve batches. This comparison is specific to amplitude evaluation.

The checkpoint and signed polynomial are unchanged. The C implementation pads the 98-column matrices for eight-wide FP64 vector loads and keeps six rows of each product in registers. It reconstructs each configuration independently, with rank-one recovery when the inverse or bond ratios grow large. It makes no mutable cache of past configurations. Exact singularities remain unsupported. Against JAX the largest absolute log difference was below 1.48 × 10⁻⁹ with no phase differences on 132 recorded, three near-node and 512 random inputs. On the three near-node cases the largest local-energy error using NetKet neighbors and the archived interpolation reference was below 9.13 × 10⁻¹³ per site. One older reference log differs by 4.89 × 10⁻⁸ from both stable implementations. Both passed the isolated reference check.

Estimate the first sampler workload from 256 × 196 × 256 × 16 production proposals, 16 × 196 × 256 × 16 proposals from the short warm-up and 65,536 × 785 padded energy connections. That requires about 18,737 host rows/s to fit four hours before any overhead. No production measurement was added. The original attempt remains incomplete.

For a preflight with the upstream Python environment, use the index and upstream revisions in [the full checks](../full/README.md). Run from this directory in a separate clean copy. The compiler flags assume GCC on an AVX-512 CPU. Keep the files and hashes unchanged between runs.

```sh
V=$(python "$INDEX/verify.py" --upstream --path)
export PYTHONPATH="$V" OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_WAIT_POLICY=PASSIVE
OMP_NUM_THREADS=2 python native.py --build --parity
OMP_NUM_THREADS=9 python native.py --bench
for ref in ref-57013 nodes
do
  python "$INDEX/verify.py" --upstream logpsi-check --instance-file instance.json --state c:square.so --params square.dat --configs "$ref.npz" --chunk-size 4096 --host-chunk 8192
done
```

On a host with adequate sustained throughput use `bash native-pair.sh fresh-output` with the original seeds. Check the corrected warm-up independently. Do not combine cards across implementations or verifier environments.

## Rehearsal with the pinned QMBL release

Use a clean Python 3.13 environment for each pin on a Linux host that supports the scorer's isolated subprocess. Point INDEX at the research-index worktree at commit 623373816a88cdcf4a35cca1fe2a03f30e2999f0. Run from this directory. Keep this branch and the index checkout fixed. Use the matching JAX accelerator plugin on a GPU host.

```sh
export INDEX=/absolute/path/to/research-index
python "$INDEX/verify.py" --pins
V=$(python "$INDEX/verify.py" --upstream --path)
python -m pip install -r "$V/requirements.txt"
python throughput.py
bash pair.sh new-upstream-attempt
```

The throughput test uses the adjacent acceptance archive. The two measurements have fixed seeds and four hours each. Do not overwrite the historical directory or reroll seeds on failure. Require successful exit, both complete sampler cards, entry and passing summary. The NetKet 3.22.4 warm-up caveat applies even on a successful rehearsal.

## Research cross-check with corrected warm-up

In a different environment install from the index's verifier/requirements.txt. Run bash research-pair.sh with a new directory. This uses the full chain and sample counts with 64-row evaluation batches and the corrected warm-up. The two pairs are distinct. Never combine cards across environments. The corrected 4,096-sweep warm-up alone calls the first model about 3.29 billion times, which requires sustained throughput above 228,000 configurations/s just to finish warm-up within four hours. Verify feasibility on the available hardware first.

The measurements in the parent directory used our own native solver. They are separate from either of these checks.
