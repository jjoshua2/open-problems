import sys
sys.path.insert(0,"tests")
from pyscf import __config__
from qrec_verify import research as R
import test_mps
from types import SimpleNamespace
print("PySCF memory target (MB)", __config__.MAX_MEMORY)
# Run the unchanged suite in a fresh process with PySCF direct evaluation.
orig=test_mps.MPS.evaluate
def score(inst,path,*a,**kw):
    card=orig(inst,path,*a,**kw)
    if card['qualified']:
        args=SimpleNamespace(cmd="mps-score",mps=path,plain=False)
        import copy
        c=copy.deepcopy(card)
        R.stamp(inst,c,R.provenance(inst,args))
        errors=R.audit_card(inst,c,"hydrogen")
        print('audit',inst["instance_id"],c['orbitals'],errors)
        assert not errors
    return card
test_mps.MPS.evaluate=score
test_mps.nk_hydrogen()
