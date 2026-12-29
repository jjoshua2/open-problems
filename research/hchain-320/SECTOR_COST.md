# Predicting storage from the retained spin sectors

The active sectors determine both storage measures exactly on the H102 checkpoints below and in [the full check](sector_cost.jsonl). [The check](sector_cost.py) compares every site separately, using dimensions from spin-projected tensors and the original fusion labels. It also checks the marginal-cost identity at all 101 internal cuts and compares against the saved trial profiles when present.

| State | Peak multiplets | Projected coefficients | Reduced coefficients | Tensor bytes |
|---|---:|---:|---:|---:|
| P256 | 256 | 8,324,179 | 2,201,281 | 17,647,228 |
| F200 | 203 | 5,287,187 | 1,398,977 | 11,228,796 |
| A200 | 235 | 5,144,394 | 1,363,865 | 10,947,900 |

Write $D(N,z)$ for a projected dimension with $z=2S_z$. The multiplicity of spin $s/2$ is $M(N,s)=D(N,s)-D(N,s+2)$ for $s\ge0$. For neighboring cuts $L,R$, the coefficient count at the intervening site is

$$
\sum_{N,u} L(N,u)\big[R(N,u)+R(N+2,u)+R(N+1,u-1)+R(N+1,u+1)\big].
$$

Use $D$ on both sides to count dense projected blocks, including any explicit zeros. Use $M$ on both to count reduced SU(2) entries. The empty and doubly occupied states preserve spin, while a single electron changes the doubled label by one. In these real block2 0.5.4 files the byte count for one site is eight times the reduced count plus 30 bytes and 20 bytes per sector of the unfused leg. That leg is the right bond for L or K and the left for R or S. Metadata outside the 102 tensor files is excluded. The two completed backward growth sweeps have a C at site zero followed by 101 R labels. Their first tensor uses the same byte formula as K. The checker handles this specific completed layout and rejects other two-site centers.

For a planner, pass 103 dictionaries keyed by (charge, twice spin) with positive integer multiplicities to `cost_profile(cuts)`. Include the two unit boundaries. Supply `forms` for byte predictions. Adding one multiplet on cut i costs `extra_cost(cuts[i-1], (N, s), cuts[i+1])` projected entries across its two neighbors. Only those two neighboring cuts need their marginal prices updated. Each charge-compatible neighbor of doubled spin $t$ contributes $\min(s,t)+1$ projection pairs per physical spin choice. A single electron has two choices.

The [per-checkpoint totals](sector_cost.jsonl) record the checks. This gives a cost for a **chosen sector layout**. Requested ranks alone leave that layout undetermined. Sequential truncation can change it, so reprice the realized tensors. A proposed layout also needs physically reachable sectors and may need a different storage model if empty projected blocks are omitted.

With the H102 environment active and the original scripts including `spin_check.py` on PYTHONPATH, run from the H102 directory. Set HERE to the directory containing `sector_cost.py` and use one process per tag. The loop includes refits and the extra growth arms. Run it after the [comparison recipes](REPLAY.md).

```sh
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
check_layouts() {
  folder=$1
  shift
  for tag in "$@"
  do
    python "$HERE/sector_cost.py" "$folder" "$tag"
  done
}
check_layouts run/high200 P256 F200 A200 HA200 HF200
check_layouts run/cost200 C200
check_layouts run/high256 P320 F256 A256
check_layouts run/cost256 C256
check_layouts run/high320 F320 A320
check_layouts run/cost320 C320
check_layouts run/high256 HA256 HF256
check_layouts run/transfer G320 U320
```
