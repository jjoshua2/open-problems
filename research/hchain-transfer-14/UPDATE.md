# Additional sequential test

Keep [the primary comparison](FORECAST.md) intact. A separate incremental test asks whether rescaling at the latest measured interval improves local decisions. At this writing H70 D160 has been scored, H102 D160 and both D200 contractions are pending. Use only the new D121 and D160 contractions as each becomes available, with p fixed at its archived value. For each cell predict the incremental D160 to D200 gain by multiplying the observed D121 to D160 gain by

$$
\frac{1-(160/200)^p}{(160/121)^p-1}.
$$

This is the same strategy as the [one-bohr continuation](../hchain-256/FORECAST.md). Compare it to the frozen model's original increment and zero. Include the existing H102 R=1 D121, D160, D200 data separately as retrospective context only. These are conditional predictions using additional computation. No change to the original predictions or threshold.
