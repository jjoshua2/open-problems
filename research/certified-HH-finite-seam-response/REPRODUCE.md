# Reproduction of exact full-phonon response product and restricted eigenvalue

From this directory with Python 3, standard library only, ordinary assertions enabled:

```sh
python -B assemble.py
python -B certify_seam.py
python -B certify_seam.py reverse
python -B subspace_check.py
python -B independent_subspace.py
python -B updated_diagnostics_check.py
python -B -c 'import json; from fractions import Fraction as Q; from independent_diagnostics import check; check(json.load(open("updated_diagnostics_inputs.json"),parse_float=Q),json.load(open("updated_diagnostics_results.json")))'
python -B -c 'import json; print(json.dumps(dict(witness=json.load(open("witness.json"))["witness"],old=json.load(open("old_corrected_result.json")),rows=json.load(open("seam_results.json"))))); print("END")' | python -B independent_seam.py
```

See README.md and SUBSPACE.md for proof. The independent seam code reconstructs every charge in site-major CAR, alternate oscillator recurrence, two directions, exact corrected old block proof. All exact inputs present, no reoptimization. The restricted minimum of the stated 8-dimensional O32 subspace is enclosed in total [-194.921700806018,-194.921700806017]. Conservative seven-decimal deterministic total -194.9217008 (higher than enclosed upper). Source DMRG printed -194.656 total, stronger margin even after rounding; no claim exact physical full-space ground or acceptance. AP entries improve internal upper only, nominal approximate DMET stronger. Independent ground observables use slightly weaker original rational trial U, not newly tightened restricted root. No public changes.
