import runpy,time,resource
t=time.monotonic()
runpy.run_path('dual_peer.py',run_name='__main__')
print(f'peer_elapsed={time.monotonic()-t:.6f} peer_peak_rss_kib={resource.getrusage(resource.RUSAGE_SELF).ru_maxrss}')
