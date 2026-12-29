"""Independent post hoc direct-kernel check, analyzed separately."""
import csv, numpy as np
from analyze import decide
from extend.readout import write
with open('extend/baselines.csv') as f:
    prev={r['instance_id']:r for r in csv.DictReader(f)}
d=decide(['out/pure-shuriken_216-'+str(seed)+'.npz' for seed in [851011,851029]],prev)
d['clean_vs_index']=bool(d.pop('record') and d['min_group_hill']>=2.)
d['z_vs_archive']=(-.43960-d['all']['mean'])/np.hypot(.00007,d['all']['sigma'])
write('extend/direct.json',d)
print(d['all'],d['clean_vs_index'],d['issues'],d['prior_z'],d['min_group_hill'],d['z_vs_archive'])
