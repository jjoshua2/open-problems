# Independently audited finite-temperature canonical t-J hole-proximity probabilities

PASS. [Author proof](AUTHOR_PROOF.md), [Independent audit](INDEPENDENT_AUDIT.md), [exact strict summary](summary.json), [matrix-free checker](independent_geometry_tilts.py), [independent directed probability checker](independent_probability.py). Actual seven finite fixed-species projected t-J sectors, 21 positive T each, 147 exact interval restrictions, 114 strict uppers and 22 quantitative lower bounds only T≥50. 27 additional exact tilts improve 42 thermal upper endpoints incl13 prior trivial. High-T lower from canonical event rank/entropy, not attraction or binding; all low T≤1 lower nonwins and pointwise reference nonwin preserved. No TDL, Tc, phase, superconductivity or measured probability claim.

Archive SHA256 d1dff0a99be17959af5126e1b313a287365b2731a552630e8e8fba1d28b43556, [manifest](archive_manifest.json), prior independently audited ground proximity archive430e57a1c7148f23b280472e2f433f47f8f73223. All four Git armor parts separately decode, concatenate in order:

```sh
for f in archive.part{00,01,02,03}.b64; do base64 -d "$f"; done > /tmp/qmbl_tj_thermal_proximity.tar.gz
sha256sum /tmp/qmbl_tj_thermal_proximity.tar.gz
mkdir -p /tmp/qmbl_tj_thermal_replay && cd /tmp/qmbl_tj_thermal_replay
tar -xzf /tmp/qmbl_tj_thermal_proximity.tar.gz
cd qmbl_tj_thermal_proximity
sha256sum -c SHA256SUMS
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python -B histograms.py --verify
python -B extra_tilt.py --verify
python -B finiteT.py --verify
```
Independent checkers read this extracted directory or parent with qmbl_tj_thermal_proximity. Assertions enabled, no GPU/network. Full author tables, exact q witnesses, seven raw official inputs/licence, logs and prior audit in archive. Author proof text preserves original pending-audit wording; separate independent PASS supplied.
