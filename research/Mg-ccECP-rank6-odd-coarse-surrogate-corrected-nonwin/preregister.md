{
  "target": "actual Atom/Mg_q0_s0_none_ccecp lowest odd L1 singlet vs triplet, no global first spin",
  "priorPeer": "e77801abae448c00a0b3d587556a753d24f8d85c",
  "priorSingletL": "-.734354",
  "priorTripletU": "-.703856130097",
  "priorRank3Cap": "-.710947",
  "goal": "primary ^1P L >= ^3P U+.005; secondary +.01 vs prior ^1P floor. Test rank6 s⊗p1,p2 low (3 magnetic each) with full 2x2 weighted inverse compression and separate rank3 reproduction. Fixed t7 6201-node mesh, no further p3 inclusion.",
  "radialChecks": "p2 lower candidates −.25,−.248,−.246,−.244,−.242,−.240; choose strongest certified rank<=1. p3 lower candidates −.23,−.22,−.21,−.20 (all below outer tail −.192857...), choose strongest certified rank<=2. p2 trial 40 inverse iterations shift−.24 with M-orthogonal p1 deflation; actual integer q exact upper/overlap. Reuse p1/s prior or improve only centrifugal upper secant on same fixed q (no new refit).",
  "effect": "same radial bins160, cos16, .001 W quantization; matrix M effect from signed sp+ two p orbitals, cell Gram exact, true fidelity via individual p1/p2 projections and norm error. Controls diagonal trace bound vs full signed offdiag, no reserve rank6 pole, exact adjacent thresholds and failures. If p3 insufficient or no fidelity then retain sharp nonwin.",
  "source": "22f0a8edc55482830b9ad652c262da1202093dcc"
}