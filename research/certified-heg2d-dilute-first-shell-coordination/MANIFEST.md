# Registered exact proof and complete replay

Read INDEPENDENT_AUDIT.md for proof review and exact scope. The original proof README had pending-audit label; independent review now passed. Run with assertions enabled, `OPENBLAS_NUM_THREADS=1 python -B independent.py` and `python -B controls.py`. `python -B complete-replay.py` prints canonical full output armor SHA; `python -B decode-complete-result.py` decodes the four ordered artifacts and checks exact hashes and 28+616 row counts. Original result Git blob is preserved unchanged; connector display was truncated, not assumed an actual file defect. These are local coordination statements in TDL then dilution, not a ground state crystal/phase identification or energy-record claim.

- README.md: 80110a1a04874865be62b3a98afecc89ba6bea0c
- certify.py: f8b37929c2e8a1a75a36877129421616677ee422
- original-result.json: 63a7d3239d57ffb91f2405c1a1634a9b7541b04c
- controls.py: a3e4a66f8542d06df917ad3c1c3a3fcfb202dbd4
- controls-result.json: fef06c442a42a47d5dff4f1ed02dea6453682588
- INDEPENDENT_AUDIT.md: f11a8f7500f1ee8ee513a1086d6c0729b1abb7e1
- independent.py: 65a94e77405ec436b10cb0d25dc7b992d91559f1
- complete-replay.py: 0d6cca98d3f26d420b2c45f8f6c57c683b705d26
- complete-result-1.b64: 09a57553f5ea9013e8702673c14c3489a53e320a
- complete-result-2.b64: a4ea570f1948abaae8a2479025be1b82b56e5799
- complete-result-3.b64: 3daae6cc9068adc8f59f0352be21d97d62295855
- complete-result-4.b64: 278ecccaf5d58f8cbedf234d74e95c560076dc95
- decode-complete-result.py: 41bf1fa75cd7b0a74fdfa3d84cc8fc925f2b5f72
