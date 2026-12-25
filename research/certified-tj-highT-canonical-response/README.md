# Independently audited projected t-J high-temperature equilibrium canonical charge response and finite-range pairing

PASS. [Author mathematical proof](AUTHOR_PROOF.md), [independent audit](INDEPENDENT_AUDIT.md), [independent checker](independent.py), [actual finite threshold table](thresholds.json). Exact archive SHA256 8e52960262cba72007a9a8ed61230a4357de637f00722cdac6b84ed3b3328609, manifest [archive_manifest.json](archive_manifest.json), all 33 source pins and live raw SHA independently matched. The author proof retains initial pending-audit wording; independent PASS is in the audit.

Projected t-J, J≥0, finite simple graph, fixed species counts. Q=max_i(Σ β|t_ij|+Σ sqrt(βJ_ij))<1 sufficient. Exact same-sector normalized charge twist and finite-relative-range bond/singlet/d-wave pair bounds, also GC. Square NN J=.4 T/t≥14; T13 fails this sufficient arithmetic gate only. 33 actual **finite** QMBL source rows, not official TDL t-J entries. Generic compatible periodic thermodynamic limit charge flux and bounded pair channel RDM, no transport, Drude, spin twist, canonical neutral density, actual Tc, phase or arbitrary full relative-coordinate pair conclusions. Prior results remain separate.

## Reproduce
Decode each armor separately in listed order; concatenate raw bytes. From this directory:

```sh
base64 -d archive.part00.b64 > /tmp/qmbl_tj_highT_canonical.tar.gz
base64 -d archive.part01.b64 >> /tmp/qmbl_tj_highT_canonical.tar.gz
sha256sum /tmp/qmbl_tj_highT_canonical.tar.gz
mkdir -p /tmp/qmbl_tj_replay && cd /tmp/qmbl_tj_replay
tar -xzf /tmp/qmbl_tj_highT_canonical.tar.gz
cd qmbl_tj_highT_canonical
sha256sum -c SHA256SUMS
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python -B check_exact.py --verify
```
Independent checker reads extracted thresholds.json (run from extracted dir or parent with qmbl_tj_highT_canonical directory). All assertions enabled. Archive includes all exact source inputs, author checker, thresholds, logs, prior geometry method and license. No generated large state files.
