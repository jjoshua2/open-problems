import json, hashlib
from pathlib import Path
from fractions import Fraction as F
a=Path('/tmp/Solid-diamond8-161-LaneA-actual-20270102');b=Path('/tmp/Solid-diamond8-161-B-correction-actual-20270102')
h=lambda p:hashlib.sha256(p.read_bytes()).hexdigest()
am=(a/'TARGET-MATRIX.tsv').read_bytes();bm=(b/'TARGET-MATRIX.tsv').read_bytes();assert am==bm and len(am.splitlines())-1==25921
sa=json.loads((a/'TARGET-STATES.json').read_bytes());sb=json.loads((b/'TARGET-STATES.json').read_bytes());pa=json.loads((a/'TARGET-PROOF.json').read_bytes());pb=json.loads((b/'TARGET-PROOF.json').read_bytes());ca=pa['contraction'];ea=pa['endpoint']
assert sa['states']==sb and len(sb)==161 and sa['modes']==pb['modes'] and len(sa['modes'])==168
assert ca['B']==pb['B_total'];assert all([z[0] for z in row]==y and all(z[1]=='0' for z in row) for row,y in zip(ca['B_ee'],pb['B_ee']));assert all([z[0] for z in row]==y and all(z[1]=='0' for z in row) for row,y in zip(ca['B_ionic'],pb['B_ionic']));assert all(z=='0' for row in ca['B_imag'] for z in row)
assert all(ca[k]==pb[k] for k in ('norm','k','n','r'))
assert ca['ee']==pb['ee_raw'] and ca['ionic']==pb['ionic_raw'] and ca['normalized_potential']==pb['coulomb_normalized']
assert F(ca['kinetic'])==2*F(pb['kinetic_raw']) and F(ca['normalized_kinetic'])==2*F(pb['k_normalized']) and F(ea['kinetic_upper'])*F(ca['normalized_kinetic'])>=F(pb['kinetic_upper_factor'])*F(pb['k_normalized'])
assert F(ea['potential_lower'])==F(pb['coulomb_lower_factor'])
assert ea['upper_total']==pb['upper_total'] and ea['upper_physical']==pb['upper_physical'] and F(ea['upper_physical'])==F(ea['upper_total'])/8
assert F(ea['upper_physical'])<F('-0.0416')
for u,v in zip(pa['geometry']['matching'],pb['geometry']['matching']):
 assert u['ion']==v['index'] and u['shift']==v['shift'] and u['delta']==v['delta']
 motif=pa['geometry']['motif'][u['ideal']]
 assert all(abs(F(q)-F(j,4)-s)==F(d) for j,q,s,d in zip(motif,v['fractional'],v['shift'],v['delta']))
r=dict(status='PASS',scope=pb['scope'],cells=25921,states=161,modes=168,byte_identical_matrix_sha=h(a/'TARGET-MATRIX.tsv'),all_state_labels_and_amp_exact=True,full_exact_contractions_match_with_kinetic_normalization_difference=True,geometry_matching_exact_up_to_label_permutation=True,upper_physical=ea['upper_physical'],upper_total=ea['upper_total'],A_final=h(a/'TARGET-FINAL.sha256'),B_final=h(b/'TARGET-FINAL.sha256'),A_proof=h(a/'TARGET-PROOF.json'),B_proof=h(b/'TARGET-PROOF.json'))
Path('/tmp/Solid-diamond8-161-correction-crosscompare.json').write_text(json.dumps(r,sort_keys=True,separators=(',',':'))+'\n');print(r)
