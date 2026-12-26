# Exporting P200 without losing signs or zero amplitudes

[The checkpoint](https://github.com/jjoshua2/open-problems/tree/1222ffc022df72ea07090f8c586ebab8c482ac12/research/hchain-102-multiplets) can feed the [JAX state adapter](https://github.com/jjoshua2/open-problems/blob/e2a4c4a186b57dc1ef397217f89f11a868ef2458/verifier/qrec_verify/external.py). This test checks the application of the wavefunction on fixed configurations. No Hamiltonian was built, no CLI scoring or isolated child was run, and no local-energy kernel or measurement is supplied. **Do not use this as a random-start scoring candidate.** A missing bond sector gives a literal zero. An off-support proposal from another off-support string can leave a Metropolis chain stuck.

## Replay

From this directory set `INDEX` to the absolute path of the research-index checkout. Use the [P200 environment](https://github.com/jjoshua2/open-problems/blob/1222ffc022df72ea07090f8c586ebab8c482ac12/research/hchain-102-multiplets/README.md) for packing. The audit is a separate process and uses the checkout's verifier modules, JAX and jaxlib 0.8.3, Flax 0.12.6 and flatbuffers 25.12.19. The test here used Linux CPU, Python 3.12 and NumPy 2.3.5. The verifier adapter was pinned at e2a4c4a186b57dc1ef397217f89f11a868ef2458.

```sh
H="$INDEX/research/hchain-102-multiplets"
export PYTHONPATH="$H:$INDEX/verifier${PYTHONPATH:+:$PYTHONPATH}"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
(cd "$H" && sha256sum -c SHA256SUMS)
mkdir unpacked
tar -xJf "$H/P200.tar.xz" -C unpacked
python pack_amplitudes.py unpacked output
python audit_amplitudes.py output "$H/instance.json"
```

[The packer](pack_amplitudes.py) copies all 9,244 spin-projected blocks into one float64 array. The lookup table gives the offset and dimensions for each valid label. The 5,208,100 coefficients and int32 lookup occupy 42,061,886 bytes in the uncompressed NPZ here. No intermediate padded matrices, operator coefficients, amplitude floor or truncated sectors are stored. [state.py](state.py) uses a maximum width of 62 in its running contraction and maps an absent block to an exact zero, with log magnitude −∞.

The adapter inputs are `--state jax:state.py:build --params output/amplitudes.npz`. For a separate fixed-configuration `logpsi-check`, use `--configs output/finite_check.npz` with the finite rows only. Its maximum log difference is undefined on −∞ minus −∞. The [audit](audit_amplitudes.py) includes all rows via `support_check.npz`, checks zero masks separately and verifies that the finite file is precisely the finite subset.

## Evidence and limits

The audit loads this trusted state through the verifier's internal JAX loader and Flax wrapper. It serializes, deserializes and evaluates a symbolic-batch StableHLO export in-process. The JAX model multiplies packed blocks from the left and tracks the parity of the number of occupied up modes preceding each down mode in interleaved order. Independent NumPy references multiply original blocks from the right and enumerate every inversion of occupied mode indices into down-then-up order. The Born rows also reproduce the independent conditional probabilities.

| Test | Rows | Nonzero | Negative | Max relative error on nonzero amplitudes |
|---|---:|---:|---:|---:|
| Born draws, seed 734 | 512 | 512 | 0 | 7.11 × 10⁻¹⁴ |
| 502 same-spin hops and 10 unchanged rows | 512 | 511 | 0 | 7.11 × 10⁻¹⁴ |
| Uniform balanced strings | 2,048 | 40 | 13 | 9.95 × 10⁻¹⁴ |

Seed 735 generates the balanced strings first, then the attempted hops. The original packer cleared the source before selecting the empty destination. Ten of 512 proposals restored the original occupation. The table covers all 512 outcomes and preserves the original seeded test. The [saved report](audit.json) shows exact agreement on sign and support in all three groups. The empirical 40/2,048 is subject to sampling fluctuations. Counting structurally admitted strings directly in the packed table gives an upper bound of **1.31434%** over the full balanced population. Cancellations can reduce support further. This check compares two contraction paths sharing the same spin conversion. It cannot establish the ground energy, initialization success or correctness of any scorer's local energies.
