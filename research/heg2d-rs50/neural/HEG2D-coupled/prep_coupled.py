# SPDX-License-Identifier: Apache-2.0
"""Reuse the full-amplitude baseline estimator on new independent samples."""
from pathlib import Path
import prepare_flow as prep
from concurrent.futures import ProcessPoolExecutor
prep.folder=Path('coupled')
import sys
prep.newseeds=list(map(int,sys.argv[1:])) if __name__=="__main__" and len(sys.argv)>1 else [644371,644372,644491,644492]
def raw(s):
    return prep.folder/f'{s}.npz'
prep.raw=raw
if __name__=='__main__':
    with ProcessPoolExecutor(2) as pool: list(pool.map(prep.prepare,prep.newseeds))
