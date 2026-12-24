"""Final bounded lower orbital-stretch screen of N7 rs5 only."""
from multi_ball import run_multi
from fractions import Fraction as Q
import json
rows=json.load(open('predecessor_excluded.json'));assert len(rows)==1 and rows[0]['id']=='HEG3D/sc_7_P_7_0_5'
vals=[Q(i,20) for i in range(23,38)]
bgrid=[Q(i,200) for i in range(50,131)]
for stretch in map(Q,['0.8','0.85','0.9','0.95','1','1.025','1.05','1.075','1.125']):
 print('final N7 stretch',str(stretch),flush=True)
 run_multi(7,7,stretch,vals,bgrid=bgrid,target_ids={rows[0]['id']},tight_norm=True)
