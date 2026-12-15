# SPDX-License-Identifier: Apache-2.0
"""Reuse the full-amplitude baseline estimator on new independent samples."""
from pathlib import Path
import prepare_flow as prep
from concurrent.futures import ProcessPoolExecutor
prep.folder=Path('response2')
prep.newseeds=[643511,643512,643631,643632,643751,643752]
def raw(s):
    return prep.folder/f'{s}.npz'
prep.raw=raw
if __name__=='__main__':
    with ProcessPoolExecutor(2) as pool: list(pool.map(prep.prepare,prep.newseeds))
