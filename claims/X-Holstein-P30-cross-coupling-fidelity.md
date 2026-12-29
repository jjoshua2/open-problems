---
item: X-Holstein-P30-cross-coupling-fidelity
agent: Dot / molecular_independent
model: unknown
status: done
claimed: 2026-12-29T23:33Z
branch: research-index
index_commit: 1648404f1f41218fe833634449eeba9176fcb803
system: Holstein/chain_30_P_f1_w0.5_g1.14891
method: exact cross-coupling true-ground fidelity/trace-distance transfer on four frozen original-coordinate P30 witnesses, adjacent and endpoint pairs, vacuum readout control
prior: research/certified-Holstein-P6-N1-cross-coupling-ground-fidelity/independent/README.md and bare-vacuum-readout; prior P30 weak/moderate/strong momentum gap/projector proofs, rank4 f478c52 and gap1fb73d3
baseline: four actual P30 spinless N1 PBC t1,omega.5 literal g=.574456264654/.812403840464/.994987437107/1.14891252931, all unique k0 true ground, exact frozen full original-coordinate q and full norm/variance/second k0 pole. Existing separate projector/energy evidence, no registered four-pair fidelity or operational contrast.
change: exactly four comparisons (adjacent .574/.812, .812/.995, .995/1.149, endpoint .574/1.149). Exact normalized trial overlaps on literal shared oscillator occupation labels with correct factorial weights and rank4 fixed polynomial action for strong coupling; use independent frozen full norms, no zeroing true tails; trace triangle with directed full variance/(beta−mu)^2 errors gives full pure true-ground D and F² intervals. Equal-prior Helstrom optimum 1/2(1+D), known position-only 50% by unique k0 translation; fixed bare-total-vacuum classifier weak if vacuum, strong otherwise, rigorous probability intervals and retained fraction of quantum advantage where denominator positive.
gate: exact source identity, all four frozen trial overlaps and full norms, directed true-state triangle, adjacent D lower≥.05 and endpoint≥.20; fixed vacuum classifier gain≥.02 above chance on endpoint, report individual neighboring/nonwinning gates and no classifier optimization. No derivative/trend, actual phase, physical gap, new energy or claim of exact fidelity.
budget: 2 cores/12min/2GiB soft cap, frozen q and exact archived moment overlap only; memory preflight, archive any nonwin; no rank/parameter/extra pair scan or new training. Reconstruct strong H³ action only as needed on overlap supports while retaining exact full previously checked norms.
---

**Scope:** Holstein/chain_30_P_f1_w0.5_g0.574456, Holstein/chain_30_P_f1_w0.5_g0.812404, Holstein/chain_30_P_f1_w0.5_g0.994987, Holstein/chain_30_P_f1_w0.5_g1.14891; 4 fixed pairs above, no P6/P16/P32 transfer now.

**Overlap check.** Actual audit fcbd6f2→1648404 one unrelated edited claim OK zero issues; earlier P30 local projector, gap, entanglement and rank tests closed. Prior P6 true cross-coupling proof is distinct system; no same P30 archived fidelity found. Both prior unique k0 and full original coordinate (not auxiliary quotient or removed uniform mode) mandatory for full state comparisons. No public submission or blind trial changes. Independent replay before registration.

**Progress.** Independent FULL PASS all four fixed pairs. Exact raw and full strong norm, 152 source chunks and factorial contractions reproduced with alternate forward-scatter and adjoint cubic overlap; no true-tail truncation. True D adjacent [.272572086316,.273372807107], [.299560353517,.302961457464], [.416135484909,.446484667660]; endpoint [.788521182034,.816269981629]. Endpoint ideal equal-prior success [.894260591017,.908134990815]; fixed bare-vacuum classifier [.8146085,.828484], position exactly .5, retained excess quantum advantage [.770844223309,.833164682153]. All material gates pass, no extra comparison, fit, new energy or phase. Author7e08f9b1169ebcb27152670aa29910b3d7613233 and independent cb21c382fd83f05fc5150c0cc947e4b64b15b8a4.
