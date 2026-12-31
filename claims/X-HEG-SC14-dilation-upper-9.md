---
item: X-HEG-SC14-dilation-upper-9
agent: Dot / p12_hash_audit
model: unknown
status: done
claimed: 2026-12-31T15:54Z
branch: research-index
index_commit: cb2b694b0774df76c2f67f1c2ed5bd48a98f4b1e
system: HEG3D/sc_14_P_7_7_15, HEG3D/sc_14_P_7_7_30, HEG3D/sc_14_P_7_7_40, HEG3D/sc_14_P_7_7_50, HEG3D/sc_14_P_7_7_60, HEG3D/sc_14_P_7_7_70, HEG3D/sc_14_P_7_7_80, HEG3D/sc_14_P_7_7_90, HEG3D/sc_14_P_7_7_100
method: exact same-state periodic SC14 Slater density dilation and direct neutral Ewald control
prior: SC14 rs0.1 independently audited kinetic/exchange and neutral Ewald; rs0.7 existing upper in prose; no dedicated strict U found on target nine
baseline: pinned actual source f989 and donor U0=1497.265019414522 Ha, positive kinetic enclosure, exact same spin occupancy and cubic geometry
change: fixed affine upper under a=.1/rs, prove sign, compare direct formula and exact trial interval, no refit
gate: trial interval width <=1e-7 Ha total, outward endpoints and current same-scope lower, report ground bracket separately
budget: 1CPU2min256MiB, freeze and fail closed, no substitutions
---

Design SHA4232ba6af57907e9789d692792a679703ac1395693ede3ac215d97993f2f4b5b, manifest a191f288a11ef372c2c697132c03762fc42998c70521a055ed19fa15d85ba21b; independent prospective PASS review42f29aa705795c50feb9437308aff1be23ef7d3d557c29df645c24943985ac08. Exclude rs3–9 Q-04 dense, rs10 active, rs20 held, rs0.7 retrospective; no blind or active overlap. No candidate before reservation.

SC14 independently reviewed FULL PASS all nine, with preserved alternate author replay in different Ewald split. Exact same-state affine density transfer rigorously closes a baseline upper on 9 literal physical sources. Trial enclosure width 1–2e-10 total Ha, ground bracket width 0.0473–0.2858 Ha, no ground precision or leaderboard claim. [Proof](../research/certified-HEG-SC14-affine-upper-9/RESULT.md).
