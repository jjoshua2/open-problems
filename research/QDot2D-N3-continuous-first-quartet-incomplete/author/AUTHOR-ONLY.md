# Author-only result; independent continuum replay incomplete/invalid.
Neither arc is independently certified. No numerical retry.

Both fixed arcs and all four corners pass in this sole forward-circular lane; assumed fixed scaled margin 1/280. Exact rational intervals remain in RESULT.json and raw corner matrices/pivots in CORNER files.

Arc/corner | L4 margin | COM margin | s2 margin | s3 margin | quartet-v-ground reserve | pole gap
a/a | 0.497980172365 | 0.455563755665 | 0.298440333233 | 1.193496947134 | 0.237236931084 | 4.873439416457 | ['PASS', 'PASS']
a/mid | 0.443231867356 | 0.481263960634 | 0.229913363009 | 1.110032510339 | 0.181743413305 | 4.786303570483 | ['PASS', 'PASS']
b/mid | 0.443788740258 | 0.481820833536 | 0.230470235911 | 1.110589383241 | 0.183523338853 | 4.786860443385 | ['PASS', 'PASS']
b/b | 0.403295409743 | 0.517681777253 | 0.175707637852 | 1.041411158525 | 0.154364715477 | 4.715627858841 | ['PASS', 'PASS']

Exact upward affine at each named trial (A,C):
TRIAL-a-m1.json ['924030049949/200000000000', '893516760383/500000000000'] dimension 128 pair count 8256 primitive count 28074
TRIAL-a-pseudo.json ['5219473781969/1000000000000', '312037717781/200000000000'] dimension 74 pair count 2775 primitive count 8310
TRIAL-b-m1.json ['2414462962881/500000000000', '1663177284551/1000000000000'] dimension 128 pair count 8256 primitive count 28074
TRIAL-b-pseudo.json ['2660813763297/500000000000', '299954115719/200000000000'] dimension 74 pair count 2775 primitive count 8310

 {'elapsed': 292.5691704750061, 'rss_KiB': 28028, 'scratch': 9503528}

Launch log:
start=1798775535 now=1798775815 remaining=608 hard=1798776435 CPU6 AS/RSS536870912 scratch134217728
end=1798775827 rc=0 scratch=9522466

