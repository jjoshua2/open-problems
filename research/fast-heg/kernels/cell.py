import sys;sys.path.insert(0,'/home/claude/vf')
def cell(inst):
    from qrec_verify import continuum as CT
    return CT.cell_from_instance(inst).A
