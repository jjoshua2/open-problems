# Does the correction add to the stronger neural trial?

Use the capped neural model of HEG2D-repair and its spectral update at 26/50. The displacement cap stays at 4. New seed 1781200 using that folder's draw routine, 24 alternating starts, 4800 warmup, 64 stride and 80 rows each, no restarts. Same rejection and uncertainty rules as refine_lock.md. Evaluate on the unmodified nodes of the respective base or transported trial. The neural state has already been optimized and may include a similar correction. This extra test follows the 30 and 50 point estimates on the plain model.

Test the sign of the paired saving with **half** the angular log correction over spectral, expecting a positive point estimate. Full strength, quarter strength, sign reversal, separate moments and their interaction are diagnostic. Check the same changes without transport as a control. Gains relative to the flat profile in refine_lock.md do not imply superiority to this separately optimized model.
