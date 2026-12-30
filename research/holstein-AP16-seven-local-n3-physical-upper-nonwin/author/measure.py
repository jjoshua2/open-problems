import resource,subprocess,sys,time,json
t=time.monotonic()
with open(sys.argv[2],'w') as f:r=subprocess.run(['./trial',sys.argv[1]],stdout=f,stderr=subprocess.STDOUT)
json.dump({'wall_s':time.monotonic()-t,'peak_child_rss_KiB':resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss,'exit':r.returncode},open(sys.argv[1]+'-resource.json','w'))
sys.exit(r.returncode)
