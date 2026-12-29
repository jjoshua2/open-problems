"""Trace literal rounds dependencies of the gas failures at the pre-audit snapshot.
Run in a clone with those fork commits fetched. No repository files are modified.
"""
import csv
from functools import cache
from pathlib import Path
import re
import subprocess
import sys

ROOT = Path(__file__).resolve().parents[2]
BASE = '869879e7e9a7a41328384bb24c2410ca4616d060'
MATCH = re.compile(r'qmbl-gas-rounds|rounds-spin|feb32fbd|bf8b163a|c964ac0d|1a1f38ac|034411e8|'
                   r'X-gas-crystals-3d|X-rounds-fcc|X-floating-crystal-2d|engine\.cpp',re.I)
SOURCE = re.compile(r'\]\((?:https://github\.com/jjoshua2/open-problems/(?:blob|tree)/'
                    r'([a-f0-9]{40})/([^ )#]+)|(log/[^ )#]+\.md))(?:#[^)]+)?\)')


@cache
def read(name):
    return subprocess.check_output(['git','show',name],cwd=ROOT).decode()


def trace():
    data = read(BASE+':FAILED.md').split('## Electron gas, 2D')[1].split('## Hubbard')[0]
    writer = csv.writer(sys.stdout,lineterminator='\n')
    writer.writerow(['id','sources_checked','keywords'])
    for line in data.splitlines():
        if not line.startswith('| F-'):
            continue
        names = sorted({(rev or BASE)+':'+(path or log) for rev,path,log in SOURCE.findall(line)})
        hits = MATCH.findall(line+'\n'+'\n'.join(read(n) for n in names))
        writer.writerow([line.split('|')[1].strip(),' '.join(names),' '.join(sorted(set(hits)))])


if __name__=='__main__':
    trace()
