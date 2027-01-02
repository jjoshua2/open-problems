#!/usr/bin/env python3
import json
from pathlib import Path
from fractions import Fraction as F
p=Path(__file__).parent
d=json.loads((p/'ROWS.json').read_text())
for r in d['rows']:
    N=r['source']['N']; u=F(r['upper_total'])
    assert u==N*F(r['upper_physical']) and F(r['lower'])<=F(r['upper_physical'])
    if r['kind']=='affine-inequality':
        donor=d['donors'][str(r['source']['holes'])]
        E0=F(donor['E']); K=F(donor['K_lower_total'])
        P=max(F(0),2*(K-E0),F(donor['pressure_lower_seam']))
        assert P==F(donor['pressure_lower'])
        J=F(r['source']['J']); assert J>F(1,2)
        assert u==E0-(J-F(1,2))*P
        assert u<E0
    else:
        assert u==F(-12512965215403678815669156,10*138574881286241946865100)
    print(r['id'],r['kind'],r['upper_physical'])
