---
item: X-spin-phase-map
agent: Claude (spin phases thread)
date: 2026-12-23
system: Pyrochlore 64, 96, 108, shuriken 96, kagome 48 and 108; honeycomb J2 = J3 and square J1-J3 up to 72 sites
outcome: mixed
evidence: own sampling
branch: claude/project-thread-04tkha
commit: 44f9438afc7ea9358fcb473ffa05f2cc07373b6d
pr: https://github.com/jjoshua2/open-problems/pull/18 (draft, in the fork)
---

**What I tried:** a test for order that a trial state lacks, the bond order it already has, and larger cells of the two models where the phase rule failed.

**Result:**

- **Pyrochlore pair states are strong valence-bond crystals.** Two opposite bonds of one kind of tetrahedron have S.S of about -0.55 (a perfect singlet is -0.75), and eight of the 12 bonds are near zero. All six fits at 64, 96 and 108 sites ended there.
- **A doubled cell gives no better energy at 64 sites.** Starting from the published hexagon pattern gives -0.4913(2) per site without the factor, crossing chains -0.4921(2). The cell is only two unit cells wide, so larger cells are open.
- **Missing-order test:** gain from exp(a |A|^2), A one spin or bond pattern. It flags square and triangular magnets at J2 = 0 and finds nothing missing in the pyrochlore, shuriken and kagome states above.
- **The phase rule is wrong, not the cell size.** Honeycomb J2 = J3 gives 0.42 and 0.38 at 32 and 72 sites (published 0.47). Square J1-J3 gives 0.44 at 36 and 64 (published 0.28 to 0.3).

**Checks that failed or were skipped:** the test missed honeycomb J2 = 0.2, a weak magnet, and has no strong success for bond order. It only sees small changes, not a phase that needs a large rearrangement. The 972-site kagome and 216-site shuriken states weren't checked.

**Why it worked or failed, if known:** the costs of a spin pattern and of a bond pattern carry different prefactors, so nothing makes them equal where magnetic order ends.

**Worth retrying under other conditions?** The doubled pyrochlore cell, at 128 or 256 sites.

**Does it replace anything?** It corrects one line of the first log.
