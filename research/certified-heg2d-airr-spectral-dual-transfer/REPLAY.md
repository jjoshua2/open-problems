# Reproduce the independently audited AIRR transfer

Source MIT files preserved verbatim in `credited_source/`. All coefficient/interval calculations are exact rational (SymPy Sturm arithmetic; no mpmath tolerance dependence).

From repository root with Python 3 and SymPy installed:

```bash
root="$PWD"
work="$(mktemp -d)"
mkdir "$work/qmbl_heg_airr_independent" "$work/qmbl_heg_radial_smear_independent"
cd "$work/qmbl_heg_airr_independent"
proof="$root/research/certified-heg2d-airr-spectral-dual-transfer"
prior="$root/research/certified-heg2d-positive-radial-smear-saturation"
cp "$proof"/{positivity.py,roots.json,finite.py,transfer.py,alternate.py,frozen.b64} .
cp "$proof/credited_source/witness_data_cycle10.json" .
base64 -d frozen.b64 > frozen.json.gz
cp "$prior"/{source_independent.json,current_comparators.csv} ../qmbl_heg_radial_smear_independent/
base64 -d "$prior/frozen.b64" > ../qmbl_heg_radial_smear_independent/frozen.json.gz
python -B positivity.py > positivity.log
python -B finite.py > finite.log
python -B transfer.py > transfer.log
python -B alternate.py
sha256sum frozen.json.gz
```

Expected frozen gzip SHA256: 0cbd865804e6b48836e6d8fd0e914c59fd4fe34aa08146073ee279ed68e6c5a0. Scope, attribution and independent analytic proof in INDEPENDENT_AUDIT.md. Original companion source's heuristic mpmath guards are not prerequisites.
