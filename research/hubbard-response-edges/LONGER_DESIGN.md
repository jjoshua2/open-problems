# Longer warm-up cross-check

Follow-up plan for both 1/8-hole cells, 26 December 2026. The [three-action 1613 test](SUBSET_DESIGN.md) was specified earlier. The 1613 configurations are now available. Before reading the three-action gain, also fix a full comparison on the same 640 draws. These two estimates share configurations. They cannot count as independent replications.

* Score all eight local energies per parent on 1613. Compare directly against the three-action computation and the earlier 933, retaining the same 1, √2, 1 and adjacent hosts. Check sampled component energies individually. Use the same sample to evaluate the bounded step with one new random allowed hop per two draws.
* Generate a separate 6×16 sample with seed 1619, 20 chains and 32 draws after 256 burn sweeps with three sweeps between draws. Score all eight shifts and the same hop design. On both cells use seeds offset by 20,000 for choosing rows and 10,000 for the hop, as in complete_edges.py.
* Compare the same windows and step sizes as in the [joint report](JOINT.md) on each cell, with individual balancing and published centers. Focus on the full eight and four even shifts at a=.12 on 6×16 and the adjacent pair and full eight at a=.06 on 6×32, all at τ=1.5. Report paired delete-a-chain errors and the absolute-edge sensitivity. Keep .06 on 6×16 as a sensitivity check.
* All comparisons are research only, fixed checkpoints and the same research sampler as 933. No reduced verifier pairs.
