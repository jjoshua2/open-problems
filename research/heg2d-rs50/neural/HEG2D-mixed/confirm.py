# SPDX-License-Identifier: Apache-2.0
from local import run_local,compare,targets,save
from geometry import run
from data import fresh_report
from safety import screen
import sys,time
k=targets[2]
if __name__=='__main__':
    start=time.process_time()
    run(k,'repeat')
    if '--hessian' in sys.argv:run_local(k,'repeat')
    save('confirm.json',dict(mapped=compare(k,'repeat'),original=fresh_report(k,'repeat'),
                             stress=screen(k,'repeat')))
    print('CPU',time.process_time()-start)
