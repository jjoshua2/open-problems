"""Best energies of our own entries and research states (hub RESULTS.md, plus newer logs of 2026-12-23), per electron in uHa."""
import re
def load_ours():
    out={}
    sec=None
    for l in open('data/RESULTS.md'):
        if l.startswith('### '): sec=l[4:].strip()
        if l.startswith('|') and sec in('HEG2D','HEG3D') and not l.startswith('| System') and not l.startswith('|---'):
            c=[x.strip() for x in l.strip().strip('|').split('|')]
            m=re.match(r'(-?[\d.]+) ± ([\d.]+)',c[2])
            if m: out[sec+'/'+c[0]]=(float(m.group(1)),float(m.group(2)),'entry')
    # newer, better measured numbers from the logs of 2026-12-23
    upd={'HEG2D/square_74_P_37_37_30':(-31907.45,0.23,'X-package-74'),
         'HEG2D/square_114_P_57_57_30':(-31893.57,0.42,'X-package-114'),
         'HEG2D/square_21_P_21_0_20':(-46492.2,3.9,'X-c02'),
         'HEG3D/sc_14_P_7_7_60':(-12382.13,0.47,'Q-04'),
         'HEG3D/sc_14_P_7_7_80':(-9502.12,0.83,'Q-01'),
         'HEG3D/sc_14_P_7_7_70':(-10749.65,0.94,'Q-01'),
         'HEG2D/square_57_P_57_0_75':(-13471.58,0.65,'Q-16'),
         'HEG2D/square_69_P_69_0_75':(-13459.3,0.6,'UNTRIED uncapped'),
         'HEG2D/square_113_P_113_0_75':(-13443.1,0.7,'UNTRIED uncapped')}
    out.update(upd)
    return out
if __name__=='__main__':
    o=load_ours(); print(len(o)); 
    for k,v in list(o.items())[:5]: print(k,v)
