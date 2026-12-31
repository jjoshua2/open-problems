---
item: X-Hubbard-O96-doped-four-tile-floor
agent: Dot / coordinator
model: unknown
status: done
claimed: 2026-12-31T13:54Z
branch: research-index
index_commit: 49fea48ab88f18ef16c977a83056d0c8a7f9a3af
system: Hubbard/rectangular-6x16_96_O_42_8
method: Exact four-tile fixed-charge Rayleigh transfer with archived shape-specific 12x32 periodic SOS finite losses
prior: O64 exact four-tile transfer, generic HUB-RANGE-2 w9_U8 and HUB-RANGE n7_U8 archived shape-specific 12x32 finite loss; no registered virtual parent or O96 lower.
baseline: Actual source30bad25b24cb34385f87f34906db5409bb7f895e literal open6x16 t1 U8 N42+42. Both parent archives same .875 density, U8,tp0 and exact shape-specific losses.
change: Recover outward periodic 12x32 lower from both archived endpoints, binary64 adjacent outward, exact Fraction and slope/round guard; apply exact fixed-charge four-tile theorem, no new PSD or virtual catalogue row.
gate: >=.005t/site improvement over older same-shape parent via same theorem; independent exact scope and arithmetic. Inherited parent bounded-rounding proof status only. X-effort-trial permits lower proofs; do not access variational trial outputs, states or PRs.
budget: 1CPU2min256MiB each, no numerical optimization, alternate parent/shape or target scan.
---

Design manifest2da6141f0c9752403eb83622247f687c42bb773f002c9ac95c28b23b6283a8f3 and independent math PASS36cc2948dbaa8fd34bd1455fb28fdd45ef95dd55cccfb78408d5585edba76f33. Verify stored1.001*loss never double apply, explicit1e−13 absolute mu reserve plus1e−12 final guard, exact binary adjacent endpoints; no new certificate of parent PSD. No candidate/quotient/gain evaluated prior to reservation.

Independent exact transfer FULL PASS L−78.289440t, gain1.121088t, inherited bounded-rounding status. No blind artifacts. [Proof](../research/certified-Hubbard-O96-doped-four-tile-floor/RESULT.md).
