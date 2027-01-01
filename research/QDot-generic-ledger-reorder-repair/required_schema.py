"""Manually authored independent required-case specification, based on source review, not any executed receipt."""
import json
from pathlib import Path
G=[]
def group(name,rows):
 cases=[]
 for row in rows:
  if type(row)is str:cases.append({'name':row,'kind':'positive'})
  else:cases.append({'name':row[0],'kind':'negative','expected':row[1]})
 G.append({'id':name,'cases':cases})
group('DILATION_AND_RESERVE',[
 'ratio4 normalization and scaled expectation',('wrong lambda','lambda'),('omitted amplitude','amplitude'),('omitted H0','H0 scaling'),('insufficient eps','physical reserve'),('wrong reserve units','physical reserve')])
group('SOURCE_ENDPOINT_AND_ARCHIVE',[
 'synthetic complete source and independent endpoint order',
 *[('wrong '+k,'source binding')for k in ('block','model','lattice','boundary','Nup','Ndn','omega','label','digest','affine')],
 ('missing','missing/duplicate source'),('duplicate','missing/duplicate source'),('swapped endpoints','endpoint order/label'),
 'exact historical source AST binding only'])
group('SCALE_AND_TICK',[
 'synthetic standalone120 and ray150 valid headers and old-style quotient directions',
 ('standalone wrong 125 scale','standalone exact raw scale'),('standalone bool scale','standalone exact raw scale'),
 ('header reversed N','raw endpoint positive/order'),('header zero N','raw endpoint positive/order'),
 ('header decimal H','raw endpoint string grammar'),('header bool H','raw endpoint string grammar'),
 ('header fraction tick','raw endpoint string grammar'),('header leading zero tick','raw endpoint string grammar'),('header plus tick','raw endpoint string grammar'),('header short tick','raw endpoint string grammar'),('header reversed tick','raw endpoint positive/order'),
 ('header bool count','standalone source count/primitive metadata'),('header string primitive','standalone source count/primitive metadata'),('header wrong n','standalone source count/primitive metadata'),
 ('header missing scale','standalone exact raw scale'),('header duplicate wrapper','standalone wrapper'),('header wrong block','raw block'),('external wrong scale','known raw source scale'),
 ('ray embedded scale','ray wrapper and producer-owned scale'),('ray duplicate wrapper','ray wrapper and producer-owned scale'),('ray wrong n','ray source n'),('ray absent wrapper','ray wrapper and producer-owned scale'),
 ('duplicate wrapper','duplicate JSON field x'),('nonfinite','invalid constant'),('wrong synthetic raw bytes digest','wrong-synthetic-raw-digest'),
 'common scale cancels and unequal scale changes quotient',
 'ceil upper floor lower independent exact',('floor upper','upper ceil'),('ceil pole','lower floor'),('one tick','upper ceil'),('wrong role','scale/role'),('unequal units','scale/role'),('common wrong scale','scale/role'),
 'same pure future frozen metadata validator and external expected digest',
 *[('metadata mutate '+k,'metadata-mismatch')for k in ('source_role','source_digest','scale','A','C','pole')],
 ('metadata A tick minus one','metadata-mismatch'),('metadata C tick minus one','metadata-mismatch'),
 ('metadata missing affine','metadata-fields'),('metadata extra field','metadata-fields'),('metadata duplicate field','duplicate-field'),('metadata nonfinite','nonfinite'),('metadata wrong expected pin','expected-pin'),('metadata malformed scale','metadata-scale'),('metadata invalid tick','metadata-tick-grammar'),('metadata invalid source hash','metadata-source'),('metadata invalid pole','metadata-pole-grammar')])
group('CHORD_AND_MIXED',[
 'exact two-dimensional bottom and valid lower chord',
 'actual normalized e1 affine Rayleigh upper at three points',
 'actual normalized 3/5 4/5 affine Rayleigh upper at three points',
 ('higher max not concave','eigenvalue-not-concave'),('false lower chord as upper','spectral-bound-direction'),
 ('incorrect affine coefficients','affine-rayleigh-mismatch'),('direct false trial upper below spectrum','spectral-bound-direction'),('unnormalized fixed trial','trial-normalization'),
 'positive normalized weighted mixed energies and separated competitor',
 ('absent','nonzero-mixture'),('too low','competitor-not-separated'),('claim pure','unprojected-not-pure'),('wrong weighted expectation','mixed-weighted-expectation')])
group('ANGULAR_SPIN_AND_CODIM1',[
 'six permutations of signed triangle',('alter sign','alternating exchange sign'),
 'K1 exact Jacobi exchange and one complex line per L sign with reflection COM0',
 ('K0','K0-or-wrong-K'),('symmetric v direction','K1-exchange-symmetric'),('missing sign','K1-sign-reflection-COM'),('wrong COM','K1-sign-reflection-COM'),
 'K2 complete rotation invariant polynomial rank and all six permutation actions, harmonic sign area and exact spin S2',
 ('symmetric quadratic','K2-not-alternating'),('area doublet','K2-not-doublet'),('K2 wrong inversion parity','K2-inversion-even'),('K2 wrong reflection','K2-reflection-odd'),('K2 wrong L','K2-L0'),
 'complete spin irreps and standard complement',('missing quartet','complete-spin-irreps'),
 'finite D exact compression and codimension-one minmax',
 ('wrong finite removed direction','codim-shift-not-PSD'),('removed zero directions','codimension-one'),('removed two directions','codimension-one'),('nonorthogonal complement','orthogonal-complement'),('interacting removal','fixed-comparison-not-interacting'),
 'm2 and m3 n0 n1 n2 radial exact levels',
 ('radial remove zero','radial-remove-n0'),('radial remove two','radial-remove-n0'),('wrong radial n1','radial-first-exterior-n1'),('wrong m','radial-m-index'),('wrong radial sequence','radial-n-sequence')])
group('COM_AND_M4',[
 'complete high angular and COM sectors',*[('missing '+k,'all scalar keys')for k in ('L4','COM','s2','s3','ground')],
 ('unknown key','all scalar keys'),('duplicate key','all scalar keys'),('zero margin','strict intervals'),('straddling','strict intervals'),('only L0','both sectors'),('wrong COM','COM +1'),('m3','m4 full exterior'),('wrong cutoff','m4 full exterior')])
group('EXTERIOR_AND_POLE',[
 'complete inherited donor synthetic actual invocation',
 'positive full exterior 2x2 Gram matrix with nonzero coupling',
 ('omit exterior','full-projection-exterior'),('omit covariance factor','full-projection-exterior'),('wrong offdiag exterior','full-projection-exterior'),
 'common positive affine denominator and strict slope',
 ('wrong beta intercept','common beta intercept/slope'),('wrong beta slope','common beta intercept/slope'),('zero pole gap','positive pole gap'),('negative pole gap','positive pole gap'),('wrong lambda endpoint','lambda endpoints'),('endpoint specific beta','common affine beta'),('upward pole coefficient','downward coefficient'),('omit 16b0','16b0'),('slope equality','strict slope'),('slope too high','strict slope'),('wrong second intercept','common beta intercept/slope'),
 'exact coupled noncommuting endpoint matrices and B/60 interior Loewner PSD',
 'quadratic over affine algebra for arbitrary rational weights and a=0 limit',
 ('lambda not square','quadratic-over-affine-identity'),('reverse coupling sign','Loewner-difference-not-PSD'),('wrong x/d Loewner','Loewner-difference-not-PSD'),('offdiag coupling perturbation','Loewner-difference-not-PSD'),('nonPSD B','non-PSD-exterior'),('zero denominator','nonpositive-pole'),('negative denominator','nonpositive-pole'),
 ('negative pivot','negative-pivot'),('straddle','nonpositive-or-straddled-pivot'),('singular Gram','singular-gram')])
group('CONTROL_COMPLETENESS/LAUNCH',[
 'synthetic launch prerequisites',('stale auth','auth exact'),('strict cutoff','forecast'),('evidence cap','evidence cap'),('prior output','no prior target'),
 'independent fabricated ledger whole strict schema validation',
 'each individual case deletion rejected','each group deletion rejected','each individual case duplicate rejected','each group duplicate rejected',
 'each individual status forgery rejected','each individual kind forgery rejected','each individual missing field rejected','each individual overscope extra field rejected',
 'each negative expected reason forged rejected','each negative observed reason forged rejected',
 'unknown case name rejected','wrong group name rejected','same-kind reordered cases rejected','mixed-kind reordered cases rejected','reordered groups rejected','empty ledger rejected','malformed group status rejected','positive with negative metadata rejected','missing group field rejected','overscope group field rejected','changed external schema digest rejected'])
if __name__=='__main__':Path('required_cases.json').write_text(json.dumps({'schema_version':1,'groups':G},indent=2,ensure_ascii=True)+'\n')
