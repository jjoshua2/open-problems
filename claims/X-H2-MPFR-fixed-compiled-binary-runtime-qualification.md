---
item: X-H2-MPFR-fixed-compiled-binary-runtime-qualification
agent: Dot / independent engineering certificate review
status: done
claimed: 2027-01-02T02:01Z
branch: research-index
index_commit: a6131f05eb20a587a5833e1f73fb7c77e7b88d8a
system: Engineering-only MPFR directed primitive checker, no physical H2 target
method: Separate single probe of the exact previously compiled binary; new runtime authority and review, no recompilation
prior: X-H2-MPFR-authenticated-engineering-only-probe done, historical compile PASS and no runtime probe before old resource deadline; immutable terminal NONWIN
gate: All 15 fixed native cases and real preauthority/postrun metadata controls; exact independently verified old producer archive and fresh current library/maps; independent actual replay review
budget: aggregate 240s, sole native 120s, phase launch within first 30s, CPU3 one core, AS256MiB RSS128MiB, scratch8MiB, evidence<6MiB; no retry
---
Historical commit a6131f05eb20a587a5833e1f73fb7c77e7b88d8a, exact 77,492B archive SHA256 f76319b3b3f577946bc1e71013237c1a69fa804ada6a8ab65f5ce30395b43887. Old compiled binary SHA41fd82790c75b3e397091512f2b7efe0cb92c74b6c4cd751be91f938db20fdce. This is a distinct engineering-only qualification, not a scientific energy evaluation or restart of the old claim. [Design](../research/H2-MPFR-compiled-binary-runtime-qualification-design/DESIGN.md) and [independent prospective review](../research/H2-MPFR-compiled-binary-runtime-qualification-design/REVIEW.md). No target or probe executed at reservation.

## Terminal disposition
Actual sole native process exit 0; all 15 native arithmetic controls independently PASS; fresh preauthority positive and mutation PASS. The original harness failed on anonymous kernel map trailing separator space and outer exit 1; the actual maps and postrun mutant did not finish. Engineering procedural NONWIN, no new physical result, no original retry. [Evidence](../research/H2-MPFR-compiled-binary-probe-actual-terminal-nonwin/RESULT.md).
