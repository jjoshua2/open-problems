# SPDX-License-Identifier: Apache-2.0
"""Rebuild energy polynomials on the new cells without changing older locks."""
from contextlib import contextmanager
from functools import lru_cache
import sys
import wave_forecast as wf, mode_bank as mb, corner_change as cc, size_eval
from pathlib import Path

@contextmanager
def convention():
    old=mb.norm_change
    @lru_cache(None)
    def delta(name):
        if name in wf.keys:return -wf.trial(wf.keys[name])[2]
        return old(name)
    try:
        mb.norm_change=delta
        yield
    finally:mb.norm_change=old

def calculate(name):
    k=wf.keys[name]
    size_eval.run(k,wf.folder,wf.file(k))
    with convention():
        mb.make(name)
        cc.make(name)
        cc.slopes(name)
    print('ready',name,flush=True)

if __name__=='__main__':
    for name in sys.argv[1:] or wf.keys:calculate(name)
