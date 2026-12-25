from pathlib import Path
import sys,json,hashlib
p=Path('qmbl_pyrochlore_even_frozen')
cache=Path('qmbl_pyrochlore_even_transfer/local_exact.json')
assert hashlib.sha256(cache.read_bytes()).hexdigest()=='16b5fa82283424bb606563d9fa445ca7539a189f8de36206f216af1debc95289'
expected=json.loads(Path('qmbl_pyrochlore_even_receipt/result.json').read_text())
s=(p/'certify_generic.py').read_text()
# Run from the published frozen source, but reverse chain and operator order.
s=s.replace("res={}","""# Swap virtual roles and negate intermediate charge labels under reversal.
A=[T.transpose(2,1,0).copy() for T in A[::-1]]
B=[T.transpose(2,1,0).copy() for T in B[::-1]]
qs=[[-q for q in v]for v in qs[::-1]]
mpo=[(dr,dl,[(r,l,O)for l,r,O in W])for dl,dr,W in mpo[::-1]]
res={}""")
sys.argv=['certify_generic.py',str(p),'--witness','selected_integer.json','--cache',str(cache),'--mode','sparse']
exec(compile(s,str(p/'certify_generic.py'),'exec'))
assert res['sparse']==expected['component_integers']
assert str(u)==expected['physical_upper']
print('INDEPENDENT REVERSED ALL FOUR BIGINT COMPONENTS MATCH')
