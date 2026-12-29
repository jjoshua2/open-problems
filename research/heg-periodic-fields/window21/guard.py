# SPDX-License-Identifier: Apache-2.0
"""Run one local CPU job in its own process group. Sum RSS including children.

The RSS trip point includes headroom for >1 GB of growth and polling lag.
Run under taskset and nice. Does not change affinity or signal any outside job.
"""
import json
import os
from pathlib import Path
import resource
import signal
import subprocess
import sys
import time


def watch(pid):
    total=0
    for p in Path('/proc').glob('[0-9]*'):
        try:
            fields=(p/'stat').read_text().rsplit(')',1)[1].split()
            if int(fields[3])==pid:  # field 6, session leader
                total+=int(fields[21])*os.sysconf('SC_PAGE_SIZE')
        except (FileNotFoundError,ProcessLookupError):
            continue
    return total


def main(log,argv):
    cores=sorted(os.sched_getaffinity(0))
    if len(cores)>4 or os.nice(0)<15 or os.environ.get('CUDA_VISIBLE_DEVICES')!='' or os.environ.get('JAX_PLATFORMS')!='cpu':
        raise RuntimeError('Start with low CPU priority, 1-4 assigned CPUs and no accelerator')
    start=time.monotonic()
    limit=8_300_000_000
    with Path(log).open('x') as out:
        def emit(**k):
            print(json.dumps(dict(seconds=round(time.monotonic()-start,3),**k)),file=out,flush=True)
        emit(cpus=cores,nice=os.nice(0),limitB=limit,argv=argv)
        p=subprocess.Popen(argv,start_new_session=True)
        peak=0
        last=-60.
        stop=False
        try:
            while p.poll() is None:
                b=watch(p.pid)
                peak=max(peak,b)
                if time.monotonic()-start>=last+60 or b>=limit:
                    emit(peakB=peak,currentB=b)
                    last=time.monotonic()-start
                if b>=limit:
                    stop=True
                    break
                time.sleep(.075)
        finally:
            if p.poll() is None:
                try:
                    os.killpg(p.pid,signal.SIGKILL)
                except ProcessLookupError:
                    pass
                p.wait()
            r=resource.getrusage(resource.RUSAGE_CHILDREN)
            emit(peakB=peak,RSSlimitStop=stop,code=p.returncode,user=r.ru_utime,system=r.ru_stime,
                 maxChildKiB=r.ru_maxrss)
        return 125 if stop else p.returncode


if __name__=='__main__':
    sys.exit(main(sys.argv[1],sys.argv[2:]))
