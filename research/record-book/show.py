import sys
from groups import *
pat=sys.argv[1]
for i in sorted(byid):
    if pat in i:
        rr=sorted(byid[i],key=lambda r:r['E'])
        print(i,json.dumps(rr[0]['params'])[:160] if len(sys.argv)<3 else '')
        for r in rr[:8]:
            print('    %.9g +- %s var %s %s | %s | %s %s'%(r['E'],r['s'],r['var'],r['bt'],r['method'],r['ansatz'],str(r['ref'])[:60]), r['flag'] or '')
