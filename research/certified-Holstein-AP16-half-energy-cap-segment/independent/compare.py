import json
from pathlib import Path
A=Path('../ap16_coupled_tradeoff')
p=json.load(open('independent.json'));s=json.load(open(A/'segment.json'));o=json.load(open(A/'score.json'));c=json.load(open(A/'candidate.json'))
for k in ('cap','lambdaCap','quadratic','endpoint0','endpoint1'):assert p[k]==s[k],k
for name in ('old','energy','residual'):
 for k in ('N','M','S','E','V','upperTicks','floorTicks'):assert p[name][k]==s[name][k]
for k in ('k','D','fraction','polyAtTick','polyAtPrevious','integerCoefficients'):assert p[k]==c[k]
assert p['root_interval']==c['rootInterval']
for k in ('N','M','S','E','V','upperTicks','floorTicks','gainVsOld','halfRequired','energyCapUpperTicks','energyGate','varianceGate','primary','stretchVariance','stretch','varianceReductionVsOld','varianceReductionVsEnergy','varianceReductionVsResidual','strictBestUpper','strictMinVariance'):assert p[k]==o[k],k
print('Independent complete endpoint/Gram-derived cap/polynomial interval and tick predicates, integer candidate, all exact moments and gates match author.')
