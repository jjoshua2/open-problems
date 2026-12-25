import os,sys
from pathlib import Path
base=Path.cwd()
sys.argv=['certify_generic','.', '--mode','sparse','--cache',str(base.parent/'qmbl_pyrochlore_generic_candidate/local_new_cache.json'),'--reference',str(base.parent/'qmbl_pyrochlore_generic_receipt/exact_generic.log')]
s=Path('certify_generic.py').read_text()
# Independently use reverse virtual direction, reversing all bond dimensions and charge signs.
s=s.replace("res={}","""A=[x.transpose(2,1,0) for x in reversed(A)]
B=[x.transpose(2,1,0) for x in reversed(B)]
qs=[[-q for q in v] for v in reversed(qs)]
mpo=[(r,l,[(b,a,O) for a,b,O in W]) for l,r,W in reversed(mpo)]
res={}""")
# Exact final comparator from independently loaded frozen JSON, not the verifier's parser.
s=s.replace("ref=json.loads(Path(args.reference).read_text().splitlines()[-1])","ref=json.loads((base.parent/'qmbl_pyrochlore_generic_receipt/result.json').read_text())['component_integers']")
exec(compile(s,'certify_generic_reverse.py','exec'))
