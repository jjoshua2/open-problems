# X-sc7-rs2-rs5-pair-amplitude (Hubbard, 2026-12-29)

Research only. No upstream submission.

src/ is a read-only copy of Claude's research/gas-pair-amplitude and qmbl-heg3d-pair-amplitude from
claude/project-thread-lvyxf2 at 1e96e096fb1ba7edc852a19a87fc9b7332173020.
Build: g++ -O3 -march=native -ffast-math -fopenmp -std=c++17 x.cpp -o x (screen.cpp and direct.cpp need -Isrc/research/gas-pair-amplitude/engine).
Engine ranges: 30 30 12 12 6 0,4 (the last is the highest lift of unlike and like spins).

Control: sc_7 rs 1 trained state 1.1203500(20) Ha/e against the recorded 1.1203491(19).
Theory starts: rs 2 0.1108699(67), rs 5 -0.0663258(63).
Training (train.sh): three steps in U,Y,S,T,3v,3a, then three damped steps adding M, 3r, 3z. Frozen states: states/rs2_b3.txt, states/rs5_b3.txt.

Screen (own sampling, 300,000 samples per seed, 48 walkers), Ha/e:
- rs 2 seed 201: 0.1108332(14), Hill 3.44; seed 202: 0.1108369(14), Hill 3.31. Listed 0.110850(1).
- rs 5 seed 501: -0.0664299(8), Hill 3.39; seed 502: -0.0664301(9), Hill 3.11. Listed -0.0664225(5).
Hill index uses k = sqrt(n) on samples redrawn by their weights, because the engine samples a flattened distribution.
Direct |psi|^2 check (direct.cpp, 65,568 samples): rs 2 0.1108330(31), Hill 2.94; rs 5 -0.0664283(24), Hill 2.90.
Crowded starts at 0.3 and 0.15 L dissolve at both densities.

entry/ holds the frozen rs 2 state. launch_pair.sh runs the research-stable 2.9.1 pair.

Pair result (entry/pair-sc7rs2-001, research only): passed. Combined 0.1108341(26) Ha/e, 15.9 uHa/e below listed 0.110850(1), 5.8 combined SE.
First sampler 0.1108375(36), second 0.1108308(36) with a tails warning (Hill 2.96). All 9 physics gates pass on both.
