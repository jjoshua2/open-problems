# Square 196 verification package

Freeze [state.py](state.py), [state.npz](state.npz), [instance.json](instance.json) and [ref-57013.npz](ref-57013.npz) together. The state keeps the original .80/.64 polynomial, changing only its evaluation at ill-conditioned hosts. [nodes.npz](nodes.npz) is a separate high-condition-number regression test. [attempt](attempt) contains the local attempt and [why it was stopped](attempt/OUTCOME.md). No valid upstream scorecard was produced.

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
