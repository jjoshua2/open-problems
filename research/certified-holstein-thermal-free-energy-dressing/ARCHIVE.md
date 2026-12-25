# Verified Holstein finite-temperature free-energy and charge–phonon dressing proof

The author packet `qmbl_holstein_thermal_free.tar.gz` has SHA-256 `2b3c00437c6338c09beba507acdd49f559f43fced6502ad912909f5089a27b64` and Git blob `099339b675b9df1e680231530c602123f4271b68`. To avoid binary content transport issues, each of its four ASCII-armored chunks is independently base64-encoded, not a split single base64 stream. Reconstitute and verify:

```sh
for part in author-archive.part00.b64 author-archive.part01.b64 author-archive.part02.b64 author-archive.part03.b64; do base64 -d "$part"; done > qmbl_holstein_thermal_free.tar.gz
printf '%s\n' '2b3c00437c6338c09beba507acdd49f559f43fced6502ad912909f5089a27b64  qmbl_holstein_thermal_free.tar.gz' | sha256sum -c -
```

Author files extracted here are unchanged; check `sha256sum -c SHA256SUMS` and `python -B verify.py | diff -u replay_final.txt -`. `INDEPENDENT_AUDIT.md` is the separately frozen audit receipt Git `22bac0ff41c491572fa6f6f8b5a38c649dffb421`. The original QMBL Apache 2.0 license is included separately for the source JSON files taken from the official repository (pinned and attributed in README). No official thermal leaderboard entry or new ground-state claim. All 12 free-energy lower gains compare to the explicit atomic-plus-band baseline; all seven negative connected local charge–phonon covariance bounds, and five nonwins, are retained. No ODLRO, phase, or critical temperature assertion.
