from fractions import Fraction as F
from pathlib import Path
import json
N,H=map(int,Path('moments.tsv').read_text().split())
assert N==394088392009113876764426589 and H==-378053260676484332109954601764
e=F(H,36*N); u=-((-e*10**10)//1)*F(1,10**10)
assert 0<=u-e<F(1,10**10)
l=F('-31.791384'); exact_l=F(-88550575360344192921649154473,2785365088392105618523029504)
assert l<=exact_l<=e
assert e>F('-27.5') and e>F('-29')
print(json.dumps(dict(N=N,H36=H,raw=str(e),upper=str(u),width=str(u-l),fixed_material=False,stretch=False,miss=str(u-F('-27.5'))),indent=2))
