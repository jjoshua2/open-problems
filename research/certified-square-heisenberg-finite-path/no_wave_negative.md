# Separate no-wave exploratory re-repair (negative, do not register)
Credited #344543 source pinned 505625a8537e4ee4f74c06ffc3eff1594dbdf064, exact finite uniform-transfer four-row manifest 04dca1cadf08fe4fec521ca9f1a86ae995ef0ad2 independent of this failed refinement. For L not compatible with periodic waves, retain only first15 ordinary/reflection Gram blocks + exact stationarity multipliers, remap columns and labels with unique sorted index, re-repair using original deterministic Gauss-Newton schedule modified to six rounds ridge1e-4 to1e-9. This is a valid positivity subset and exact end contraction, not assumption that deleting incompatible wave terms preserves proof quality. Source seed optimized jointly with waves; large residual initial -2.8816, full-step no-wave re-repair failed to improve even initial candidate. Bounded trial stopped after six rounds. Exact output and witness hash:
SOURCE 192986 505625a8537e4ee4f74c06ffc3eff1594dbdf064
form dimensions [312, 301, 324, 313, 629, 170, 160, 160, 151, 316, 276, 472, 277, 92, 77, 44, 44, 44, 44, 44] moments 42828 entries 7942134
NO WAVE REPAIR 42820 moments 7705398 entries
decoded trial bound -2.881625481195407
repair round 0 trial bound -21.009525218972623
repair round 1 trial bound -14.934534465975183
repair round 2 trial bound -7.275682466540498
repair round 3 trial bound -4.742351398887137
repair round 4 trial bound -3.3610933038528312
repair round 5 trial bound -3.1055215928136715
NO WAVE EXACT A B S 38195806851542431638924907039965577216 89119508905156066695262121467096072192 133010224970270043923694590031961260032 L1 -54381431145653757/18871790071447552 -2.881625481195407
NO WAVE TDL -1951449184182908695803/943589503572377600000 -2.0681124332083285
NO WAVE WITNESS SHA256 117ab6e1f8ce31668f8d45fe467bd7dceb02d994f4d8e45b8756600a40f0cbdf

Reproduction code blob 79fc1a8b39369d4c2b4da0099959301d065eaeb8; exec after exact original source with __name__='audit'. No registerable improvement; do not describe failed optimizer as impossibility. A better starting point from a genuinely no-wave witness such as #296230 (reported -0.675110, slightly weaker than active -.67502131148) with small damped steps might be worth future work, but continuing large undamped repairs from this incompatible seed is not. No public refs changed.