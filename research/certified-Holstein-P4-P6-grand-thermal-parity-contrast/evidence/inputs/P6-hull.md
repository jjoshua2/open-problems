# Exact sequential grand-canonical charge staircase in finite spinless Holstein P6

Six-site **periodic** spinless Holstein, t=ω=1, g=1.5, full infinite oscillator. All particle-number sectors use the same periodic seam (even-N auxiliary P, not the catalogue AP cases). Exact inherited canonical energy intervals, plus particle-hole relation E(6−N)=E(N)+(9/4)(2N−6), yield **0→1→2→3→4→5→6** as μ increases. No charge sector skipped. At an actual crossing exactly the two neighboring charge sectors coexist; mixtures can have intermediate expected number. Each crossing bracket encloses a single true crossing, not an interval of actual coexistence.

| Crossing | μ/t lower | μ/t upper |
|---|---:|---:|
| 0→1 | −3.146900000000 | −3.145855201729 |
| 1→2 | −2.854144798271 | −2.736672106275 |
| 2→3 | −2.700851519292 | −2.584423625423 |
| 3→4 | −1.915576374577 | −1.799148480708 |
| 4→5 | −1.763327893725 | −1.645855201729 |
| 5→6 | −1.354144798271 | −1.353100000000 |

Interior plateau lower widths: N1/5 .291710403458t, N2/4 .035820586983t, N3 .668847250846t. Max crossing enclosure width .117472691996t<.12; all five strict lower widths>.03. Exact independent Fraction corner bounds agree every author BigInt output and historical controls, plus 42 all-other-charge checks at certified representative midpoints and 30 nonadjacent margins across crossing enclosures. Old B/Δ1/Δ2 exact reproduction; sharpened E3 implies nested negative binding B in [−.269721172848,−.035820586983]t, while historical .05 magnitude gate remains NONWIN. PH symmetry about μ/t=−2.25 exact. No new energy/solver.

This contrasts with the [spinful P4 paired staircase](../certified-Holstein-P4-even-grand-charge-staircase/RESULT.md), with different spin, size, coupling and oscillator frequency; it does not establish a causal effect of spin alone or a bulk pairing mechanism. Finite-model full grand hull only.

[Independent exact review](evidence/REVIEW.md), [complete exact Fraction output](evidence/INDEPENDENT.json), [additional controls](evidence/CROSS-CONTROLS.json). Reproduce in evidence directory: `sha256sum -c FINAL.sha256`; `python3 -B independent.py`; `sha256sum -c FINAL.sha256`. Author exact BigInt body was executed in hosted V8, byte-identical to AUTHOR.json, with output frozen in AUTHOR-HOSTED-REPLAY.json. Original combined Node under128MiB guard was silent and interrupted (exit130), cause unconfirmed; unchanged actual scientific arithmetic separately replayed and failure evidence preserved. Independent complete manifest SHA8002c5323218dbc9cf1070898f8e115d38942e458fc5316430fdee9cc1425c19.
