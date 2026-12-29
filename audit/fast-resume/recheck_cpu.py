"""Run the two original RBM fixtures on a busy CPU with longer deadlines only.

Use a fresh checkout of verifier c33ce403 and an external TMPDIR.
Linux example (set CPU to a permitted core):
    chrt --idle 0 taskset -c "$CPU" python -u recheck_cpu.py /path/to/verifier
"""
import hashlib
import os
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory


def test(root, name, case, original_cap, timeout, expected):
    path = root / 'tests' / ('test_' + name + '.py')
    data = path.read_bytes()
    actual = hashlib.sha1(b'blob %d\0' % len(data) + data).hexdigest()
    if actual != expected:
        raise RuntimeError(f'Unexpected fixture {name}: {actual}')
    src = data.decode()
    cap = '"--max-hours", "' + original_cap + '"'
    timer = 'timeout=' + str(timeout)
    assert src.count(cap) == (2 if name == 'score' else 1)
    assert src.count(timer) == 1
    out = src.replace(cap, '"--max-hours", "6"').replace(timer, 'timeout=23400')
    with TemporaryDirectory(dir=root) as d:
        target = Path(d) / ('deadline_' + name + '.py')
        target.write_text(out)
        print(f'{case}  original blob {actual}', flush=True)
        return subprocess.call([sys.executable, '-u', '-m', 'pytest', '-vs', str(target)+'::'+case], cwd=root)


if __name__ == '__main__':
    root = Path(sys.argv[1]).resolve()
    print('scheduling policy',os.sched_getscheduler(0),'idle',os.SCHED_IDLE,'affinity',os.sched_getaffinity(0))
    rc = test(root, 'isolation','test_state_cannot_patch_the_scorer_or_forge_files','0.05',1800,'2e79ced58772d0738604f13d2bbd1a8784bdeb06')
    rc |= test(root, 'score','test_cli','0.2',900,'30ca636012622a92ea123a6cf9c49e45ce32e941')
    sys.exit(rc)
