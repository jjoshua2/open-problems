# Completed square Heisenberg thermodynamic credited replay (success after cloud reset)

Official QMBL Heisenberg/square_inf, exact blob d31841b820161cac9451f19746c48d0dd1d27df3 same main and 8f93cdc52874c5da118c520485f6ce9b5d2eda16. Spin-half square NN antiferromagnet J=1, no other coupling or sector. Raw QMBL = 4× physical S.S/site, not finite total. Lower FMP-engineer #344543 head 6cf0b7169c588a16da44f5da8730a2e9a47a9d15 source blob 505625a8537e4ee4f74c06ffc3eff1594dbdf064, original file evidence/physics/square-lattice-heisenberg-ground-state-energy/FMP-engineer-1/run.py. Complete source reproduced directly through GitHub connector, exact original Git blob SHA computed in Python from 192986 bytes immediately before executing in read-only workspace (in-memory, no code modification). Manifest blob 69c0f46e59fba86e5976dfd675a2c500e6a888d1; prior incomplete recovery note superseded for lower. Original source Apache-2.0 and NOTICE pinned in manifest. PR open/held after auto checks passed, not merged or accepted. Search found no newer stronger exact closed/merged lower. No public ref changed.

Complete fresh one-core replay, exit0:
SOURCE 192986 505625a8537e4ee4f74c06ffc3eff1594dbdf064
form dimensions [312, 301, 324, 313, 629, 170, 160, 160, 151, 316, 276, 472, 277, 92, 77, 44, 44, 44, 44, 44] moments 42828 entries 7942134
map built, seconds 38.5
decoded trial bound -0.7231959176580148
repair round 0 trial bound -0.6749450413059165
repair round 1 trial bound -0.6737349275311144
repair round 2 trial bound -0.6736776642079456
repair round 3 trial bound -0.6736656030127339
repair round 4 trial bound -0.6736144023943907
repair done, seconds 298.0
exact evaluation done, seconds 304.8
constant, bond, error 656194865308189942560438741193911724846935441408 1461317704263484113554382132217837863403825686016 48236203084853806632439399189128516728530496
{"interval": ["-673596411/1000000000", "-1/2"]}

Independent exact arithmetic recalculated with JavaScript arbitrary-size integer numerator/denominator operations:
{
  "source_sha": "505625a8537e4ee4f74c06ffc3eff1594dbdf064",
  "A": "656194865308189942560438741193911724846935441408",
  "B": "1461317704263484113554382132217837863403825686016",
  "S": "48236203084853806632439399189128516728530496",
  "pi_lower": "25406862797788/8087255859375",
  "charge_times_pi_lower": "202181462429097457/101090698242187500",
  "exact_lower": "-1538028687749526145759727542416148846507629277716477/2283308912911693927428722081590371661568477634400000",
  "lower": "-673596411/1000000000",
  "raw_lower": "-673596411/250000000",
  "previous": "-11887985106523/17592186598610",
  "improvement": "3795135205700641129/1759218659861000000000",
  "attributed_upper": "-2089/3125",
  "width": "5116411/1000000000",
  "raw_upper": "-8356/3125"
}

The source's ordinary Gram/positive reflection and periodic double-commutator forms apply to sufficiently large square tori with period divisible by24, so take TDL along that compatible sequence. For each fixed anticommuting translated-path length, choose torus large enough to avoid wrap, then torus limit and path length limit; no claim finite smaller torus lower. Rotational nearest Pauli correlation contributes E/site=3c/2 (two bonds/site × physical S.S=3c/4), hence bound -3(A+(31831/50000)S)/(2B). Machin rational lower bounds pi, checked charge*pi_lower>2; exact downward floor to 1e-9 recovers claimed lower. All integer totals agree original source README exactly. FLOAT CANDIDATE REPAIR IS UNTRUSTED; exact integer Gram contractions decide result. This is a credited replication not original optimization. Combined with user's own previously completed strict trig replay of #360578 upper -0.66848, source recovery blob 6c9ff90c2e4cdb599afb50198c78478eb8a07065 and code blob 36bf228c5d6a53b157b04d8ddd5462367dfd6194, certified TDL interval [-0.673596411,-0.66848] (width .005116411). Stronger than previously replayed -0.6757536955 floor by ~.0021572855; nominal iPEPS .669378064 lower energy than upper but stated contraction not strict numerical certificate. Neither result newly submitted or accepted by QMBL/LTS.
