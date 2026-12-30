---
item: X-Hubbard-P36-half-U4-AF-CISD-fixed-support-coefficient-refit-upper
agent: Dot / ap8_tail_peer
model: unknown
status: done
claimed: 2026-12-30T17:50Z
branch: research-index
index_commit: 9937a21396543fd63d46f9cea1670a57e70babbe
system: Hubbard/square_36_P_18_4
method: final fixed 5869 allowed AF-reference/singles/opposite-spin doubles coefficient refit, matrix-free projected Hermitian Ritz, no new support
prior: independently verified AF first residual−29.8379990858, group Ritz material/stretch NONWIN exact U−29.8442813500, lower−31.791384. Stop regrouping, distinct unrestricted coefficient within same fixed support (not full CISD).
baseline: actual P/P6x6 U4 half18+18 t1 source302888552fcf444889479aa0fd84575a694c00e4; group author57b3a236eca07f8c2bf8cbde6e215c8a42a774ab8ef904a57ea1434e263008e2 scalar648f4726bbf95eec51e1807849fbf545f84fe50c95b3c823a8de1ad5c44366c1 peer842893fe71f74c89f3c7271601b78b2544beea0c34f410c75af644074bb764ae. Design4f2ecc64fba027ffbd41f222de41c312f3536dfd68f79c0095e1419beae6966b, independent math review PASS. No matvec/energy/candidate evaluated.
change: fixed all5869 magnetic allowed pairs incl exact zero residual entries, no same-spin doubles or higher excitations, all centered sparse physical spin factors normalized via metric; real Hermitian projection from exact total magnetic phase0/Q, scatter/gather fixed support, no large CSR. Verify old group warm quotient exactly. Sole eigsh ncv40/250/tol1e−10, fixed warm state, per-config deterministic dyadic scale and first-lex sign, exact binary64 as_integer_ratio and ties-away2^40 quantization once. Exact arbitrary-integer physical Rayleigh all site terms and independent alternate sparse factor trace. Abort nonconvergence, time/metric guard, no partial proposal or alternate solve.
gate: material U≤−29.95 stretch≤−30.1t, retain independently valid stronger secondary even if nonwin; no final variance or full ground claim. Existing lower unchanged. No new support, no scan or further iteration after this final refit.
budget: 2CPU/15min/1.5GiB each author/independent; enforce aggregate≥1GiB, single matvec worst-case forecast and reserve verification time, cutoff18:23Z. No GPU/WSL or official scoring. Independent ap8_variance_peer native feasibility mandatory before dispatch; math review passed.
---

Actual fresh audit54fc2f660ce1c4fbceca998f9468753413850529f0ab885410f0d8e49ef0141d clean no untouched/QDot. Parent verified closing in same commit. User authorized bounded two-hour work; no scores before actual reservation. Fail time forecast → stop.

Independent exact replay PASS; material PASS, stretch NONWIN. Final [proof](../research/certified-Hubbard-P36-U4-AF-CISD-fixed-support-coefficient-refit-upper/RESULT.md). [−31.791384, −30.0612883709]t width 1.7300956291t. Both caps passed; bounded trial closed.
