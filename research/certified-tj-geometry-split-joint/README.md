# Exact t-J geometry split and joint lower bounds
Author frozen archive 517845 bytes SHA256 1ee64c54c7752b74c5a8aaf8a80952c8dbf818c6dff925f839f850c8819c9eed. All eight text armor blobs read back and byte-compared with the original part files.
```sh
for p in qmbl_tj_geometry_split.tar.gz.part*.b64; do base64 -d "$p"; done > qmbl_tj_geometry_split.tar.gz
sha256sum qmbl_tj_geometry_split.tar.gz
tar xzf qmbl_tj_geometry_split.tar.gz
```
Use manifest.json for exact part hashes. Run author checker with assertions enabled: geometry.py, certify.py --verify, extension.py --verify, joint.py --verify inside unpacked directory, one CPU. Independent scripts in this folder run from the unpacked directory (use their absolute path or copy them). Independent-audit.md explains method/scope and checks. Exact final_candidates.json lists nine first active floors and one actual strict improvement; all 33 cases and all failed/dominated candidates retained in author archive. No leaderboard approval or first-ever claim. 
