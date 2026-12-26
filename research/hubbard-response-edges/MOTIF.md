# Exploratory test of a cheap multiplier

The weak first 6×16 ratio test motivated a different low-cost approximation. Use only older [direct](DIRECT.md) data to fit features that sum local spin, charge, double-occupancy and plaquette patterns. Share one coefficient vector across 6×16 and 6×32, center separately and cap the correction at 10% with tanh. The fitted quadratic model includes signed and absolute edge cost and a variance penalty. Its in-sample prediction is just .00001066 per site. The script fixes all features and coefficients before testing them on the new rows.

Apply it to one, three and eight translations with no holdout refit. Treat all results as exploratory. This choice was made after seeing the first 6×16 stripe results, before the 6×32 and repeat 6×16 analyses. No new comparator or official submission.
