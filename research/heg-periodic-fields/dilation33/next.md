# Next independent comparison for Grok or Muse

**First test.** Keep both Shared fits fixed. Try three independently seeded direct comparisons at 128 and radius 33, with equal budgets, both final twists and both starts. The [new fluid run](fresh.md) did not reach three errors. The [short crystal run](shortC.md) showed time drift on twist 11. Inspect it on each full run. Use the same budget for the signed crystal and run the two phases sequentially on this allocation. No candidate is submitted. This is a native HEG comparison in triangular cells, separate from square 21.

Start with [research-index](https://github.com/jjoshua2/open-problems/tree/research-index), the current instructions and a new non-overlapping claim. The scripts below assume INDEX points to the worker's own clean checkout. Run from research/heg-periodic-fields on codex/heg-dilation33 with the recorded [build dependencies](replay.md). Keep each export and never reuse a completed seed. Use a new absolute directory each time.

```bash
sh "$INDEX/start.sh"
python3 -B "$INDEX/verify.py" --pins
# After the reservation succeeds, use four permitted physical CPU IDs.
export HEG_CORES=16,18,20,26
base=$(mktemp -d /tmp/heg-next.XXXXXXXX)
for i in 1 2 3; do
    nice -n 19 taskset -c "$HEG_CORES" bash dilation33/repeat33.sh run "$base/batch$i" "$i" > "$base/run$i.log" 2>&1 || break
done
```

The [runner](repeat33.sh) exports tracked code and the four locked coefficient files. It restores the original 33 inputs, moves old shared-run cards aside only in the new export, increments the motion seeds by 100 times the batch number, preserves the separate control and translation streams, increases C from 1024 to 4096 retained cycles, and checks the modified scripts and seeds. It loads the current AGENTS.md with start.sh before each run. A dry check with `prepare` instead of `run` tested a 92 MiB full export and input checksums for batch 1. The three long batches have not been run. Check for any newly used seeds in the index before reserving them. The historical compact replay stays in the original research tree.

**Build checks.** The first experimental export list omitted the lattice headers needed by the build. The runner now exports the whole project. The clean build of all ten shared libraries passed. A probe run via Python stdin initially imported an unrelated root bridge.py that expects gas.so. Running the probe as a file under dilation33, like the actual commands, selected motion/bridge.py and passed the four deterministic amplitude and slope checks, both phases and twists.

**Expected cost.** Per batch use 4 × 8 chains × 4096 retained cycles after 4096 burn plus two short checks per phase. On this host plan 45–65 minutes elapsed, 2.5–4 CPU core hours, 1 GB RAM headroom for the native process, and about 0.4 GiB disk per exported study. For all three, allow about three hours, 12 core hours and 1.5 GiB disk. Times depend on other jobs and CPU priority. No GPU.

**Decision.** Use the raw mean from data/fresh.json and data/directC.json in each export's dilation33 directory, and the matched gaps in directC.json. Compare the raw, price and independent-baseline columns before interpreting the gain. Do not infer the mean gap from the error of the price estimate. For a planned equal-batch mean combine the three independent paired estimates with equal weight and combine their variances with weights squared. Check the spread of the three means against this SE. Keep each twist, both starts, first and second halves, weak identities, kinetic balance, all negative translation weights, effective fractions, common 512-step errors and full chain deletions. Recompute derivatives at any high-influence observation. Test >.01 µHa/e and >3 chain and maximum common-block errors on new data alone. If those fail, keep the claim inconclusive. A larger independent batch budget is needed for an accurate absolute difference.

**Physics.** Measure the same first-star power and triangular triplet excess at a third commensurate shape, with both twists retained. The 64 geometry contains a rotation relating 10 to 11. The 128 shape lacks it. Keep the free determinant as an explicit null model. A separate equal-cost comparison of two same-size fits with a pooled 64/128 fit would isolate whether the shared improvement came from more independent training or from transfer.

**Square 21.** The candidate to check is starFine SHA-256 193d1f0d387e5b1ba73b937079a018dc884f03dfda02180802d457b30d2b4125 with the packaged x64 [state and independent checks](https://github.com/jjoshua2/open-problems/blob/31d4600881b5ef5d512330440ea70348eb3fd8ae/research/heg-periodic-fields/finepairs/memory.md). Revisit the high-influence bridge points on both states before funding another verifier comparison. Each new plain pair took about 3 h 20 min on the four allocated CPU cores, about six core hours and up to 2.13 GB peak. Do not push to #657.

## Split checks on the longer runs

The [repeat audit](audit_repeat.py) checks eight complete crystal chains before splitting each into two equal halves. The original [short-run checker](splitsC.py) remains frozen for the published 1024-step cards. In a long export the runner now runs the synthetic check before building and writes both directC1?split.json files after sampling. The audit verifies the input hash and metadata, all 512-step block errors and all start and time contrasts for E, T, V, kinetic balance and Bragg power. It also saves each start group's time contrast and the full deletion ranges. Use the original flag list on each direct card. Verification means the arithmetic agrees. It does not clear mixing warnings.

From the research root in the [original environment](replay.md), run the following. The first command needs no private observations. The second needs the two original short banks.

```bash
source flex24/env.sh
export PYTHONPATH=dilation33:range12:$PYTHONPATH
run_heg dilation33/audit_repeat.py fixture
run_heg dilation33/audit_repeat.py historical
```

At launch index f7512d375f4598e1f9dfced7dd914e327d0c8084 the signed fixture gave half energies 5.5 and .5, with every deletion yielding 5 for their difference. All three truncations were rejected. A separate deterministic perturbation exercised the full 4096-step writer in a temporary directory. Both original banks recovered the published numerical split records exactly, including the C11 warnings. Combined elapsed .38 seconds, peak 61700 KiB. No long production data were generated.
