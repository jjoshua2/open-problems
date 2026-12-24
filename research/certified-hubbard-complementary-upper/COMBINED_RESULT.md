# Final compact joint replay (cloud, one CPU)

Standalone run.py 486406 bytes, README+claim included 490689 bytes. Python 3.12.16, NumPy 2.3.5; no network/extra files. Run exited 0 and claim comparison passed. Exact lower 129.49152 s; independently credited upper 311.49055 s; total 440.98207 s (excluding negligible process setup). Peak RSS 1125236 KiB = ~1.073 GiB. Empty stderr. Final interval [-0.844222,-0.68782524]; conservative claim [-0.84423,-0.68782].

Lower exact raw matches separate repaired certificate byte-for-byte. Upper exact raw equals 16x-radius result of separate upper replay. Original ext28 lower remains stronger (-0.844179), separate and unchanged. Attributed raidwaleed raw upper replay with author's original radius gave -0.68782627; joint result adds 16x slack and rounds conservatively. No new original upper or official accepted result claimed. This package is a reproducible research demonstration, not an external submission.

The cloud wall time is below 600s; upstream author's CI upper alone took 433s, plus our exact lower 129s leaves ~38s margin if similar lower performance. CI hardware differences may exceed limit, so verify on real CI before asserting acceptance. Both original source licenses/NOTICE preserved.
