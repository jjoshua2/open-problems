from pathlib import Path
import subprocess,resource,time,json,os
# Single process, exact finite census. POSIX resource cap with external time timeout.
assert int(next(x for x in open('/proc/meminfo') if x.startswith('MemAvailable:')).split()[1])>=1048576
t=time.monotonic()
def cap():
 resource.setrlimit(resource.RLIMIT_AS,(512*1024**2,512*1024**2))
p=subprocess.run(['python','checker.py'],timeout=120,preexec_fn=cap)
r=dict(elapsed=time.monotonic()-t,peak_kib=resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss,exit=p.returncode,scratch_bytes=sum(f.stat().st_size for f in Path('.').glob('*') if f.is_file()))
Path('resources.json').write_text(json.dumps(r,indent=2)+'\n')
assert p.returncode==0 and r['peak_kib']<=512*1024 and r['scratch_bytes']<=128*1024**2
