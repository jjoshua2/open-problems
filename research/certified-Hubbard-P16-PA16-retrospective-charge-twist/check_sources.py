#!/usr/bin/env python3
"""Verify the frozen retrospective source snapshots against immutable Git proof docs."""
import hashlib, re, subprocess, sys
from pathlib import Path
if not __debug__:
    raise RuntimeError("Run without -O.")
repo=Path(sys.argv[1]).resolve()
bundle=Path(sys.argv[2]).resolve()
pin="e79ab95bf56b428bcf84aa237e029fc67bc4adaa"
count=0
for s in sorted((bundle/"sources").glob("*.md")):
    m=re.fullmatch(r"(Hubbard-(?:P|PA)16-half-U(?:2|4|6|8)-(?:cone-FP32|fixed-ground-trial))-(CLAIM|RESULT)\.md",s.name)
    assert m,s.name
    k,kind=m.groups()
    path=f"claims/X-{k}.md" if kind=="CLAIM" else f"research/certified-{k}/RESULT.md"
    data=subprocess.check_output(["git","-C",str(repo),"show",pin+":"+path])
    assert data==s.read_bytes(),s.name
    blob=hashlib.sha1(b"blob "+str(len(data)).encode()+b"\0"+data).hexdigest()
    print(s.name,blob,"exact snapshot match")
    count+=1
assert count==32
print("PASS: 32 exact pinned proof/claim snapshots; no new model evaluation.")
