# Exact replay inputs

See README_ERRATUM.md for the corrected positive-temperature nonwin count (14; exact rows unchanged). All dependencies are immutable Git blobs in this directory. Concatenate original thermal armor parts in numeric order:

```sh
cat original_thermal_armor.part00 original_thermal_armor.part01 > original_thermal_joined_armor.txt
python -B concentration.py frozen_thermal_verify.py weighted_rows.json registered_h8_refine_rows.json original_thermal_joined_armor.txt
python -B entropy.py prior_entropy_verify.py prior_entropy_rows.json
python -B thermal_pair.py h8_result.json h14_rows.json
python -B pair-primal.py
```

See independent audit for the alternate concentration replay and exact hashes. Both finite trial anchors are already independently audited; h8 conservative Rayleigh upper estimate, h14 explicit Rayleigh; no new energy registry row from this parameter transfer.
