import json,os,resource,sys,time
mode=sys.argv[1]; assert mode in ('fixture','fixture-nonzero','fixture-timeout')
assert 'DIAMOND_TARGET_TOKEN' not in os.environ
assert len(os.sched_getaffinity(0))==1
assert resource.getrlimit(resource.RLIMIT_AS)==(96*1024*1024,)*2
if mode=='fixture-timeout':
    time.sleep(8)
print(json.dumps({'marker':'UNRELATED_LAUNCHER_FIXTURE','mode':mode,'cpu':list(os.sched_getaffinity(0)), 'as':list(resource.getrlimit(resource.RLIMIT_AS)), 'monotonic_ns':time.monotonic_ns()},sort_keys=True),flush=True)
if mode=='fixture-nonzero':sys.exit(23)
