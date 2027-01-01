# SPDX-License-Identifier: Apache-2.0
"""Use an isolated import path to alter only the guide denominator."""
import hashlib
from pathlib import Path

ROOT=Path('work/pulse33/src')
SOURCES=[
    ('dilation33/sample.py','5601728b0277d4ab82fc10ac3a1ef32302fb6f15d8adf2d9b017f69cd1d6c6c7',3,'s.n'),
    ('flex24/innerdirect.py','c776dfacc59184c8acd7ab211468488e31981b0269ec54267c7fae25f4e5622c',4,'s.n'),
    ('range12/inspect12.py','f5ea380f0e770c39628c5410e2046b197be43b469ef147614dd8e39b4054a43d',3,'n')]


def generated():
    out={}
    for filename,digest,count,var in SOURCES:
        src=Path(filename)
        assert hashlib.sha256(src.read_bytes()).hexdigest()==digest
        z=src.read_text()
        old='/(3*'+var+')'
        assert z.count(old)==count
        new=z.replace(old,'/('+var+')')
        if var=='s.n':
            assert new.count('3*s.n')==1 and "c['leaps'],3*s.n" in new
        out[ROOT/src.name]=new.encode()
    return out


if __name__=='__main__':
    ROOT.mkdir(parents=True,exist_ok=True)
    for path,raw in generated().items():
        if not path.exists():
            with path.open('xb') as f:
                f.write(raw)
        assert path.read_bytes()==raw
