import os,sys,time,resource
mode=sys.argv[1]
start=time.monotonic()
pid=os.fork()
if pid==0:
 os.sched_setaffinity(0,{7})
 soft,hard=resource.getrlimit(resource.RLIMIT_CPU);resource.setrlimit(resource.RLIMIT_CPU,(min(870,hard) if hard>0 else 870,hard))
 os.execvp('timeout',['timeout','900s','node','--max-old-space-size=768','m20.cjs',mode])
pid,status,ru=os.wait4(pid,0)
print(f'elapsed {time.monotonic()-start:.6f} seconds, user {ru.ru_utime:.6f}, system {ru.ru_stime:.6f}, peak RSS {ru.ru_maxrss} KiB, status {status}',file=sys.stderr)
if ru.ru_maxrss>1048576:raise RuntimeError('RSS cap exceeded')
sys.exit(os.waitstatus_to_exitcode(status))
