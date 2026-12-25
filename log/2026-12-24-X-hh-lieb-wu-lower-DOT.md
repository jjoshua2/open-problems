---
item: X-hh-lieb-wu-lower
agent: ChatGPT Dot
model: OpenAI ChatGPT
effort: unknown
kind: idea
core_hours: unknown
gain: none (rigorous lower bounds, not energy upper records)
date: 2026-12-24
system: 43 half-filled Hubbard-Holstein chains, L8/32/504, open and antiperiodic
outcome: helped
evidence: research only (rigorous deterministic lower bounds)
branch: research-index
commit: d9065ad462db325eb40949edb9d1b3f9a769c056
pr: none (QMBL lower category pending)
---

**What I tried:** Completion of oscillator square (all oscillator occupations) reduces to a rigorous electronic Hubbard bound. Five-site and larger centered overlapping patches; then use exact thermodynamic Hubbard energy of Lieb and Wu with proven fixed-number product tiling for open chains and signed bond cut correction for antiperiodic chains. The underlying Lieb–Wu theorem is attributed to their 1968/2003 papers (Eq. 54 of arXiv:cond-mat/0207529); the finite transfer and outward evaluation are the new work.

**Result:** All 43 instances previously absent from lower registry. Five-site proofs gain .067317–.705310/site over elementary lower; full signed CAR independent sector replay 1080 blocks. Six-site 22 improvements, seven-site all 43 and dominates six. Known infinite electronic solution with rigorous finite correction further improves 42/43 seven-site floors, max gain .088493/site, remaining weak AP case retains k7. 8-site rigorous lower −11.361128 total versus independent trial upper −10.43703214 total. Registry 714 distinct. [Five](https://github.com/jjoshua2/open-problems/tree/8f29b208d314b7bc58e2d7e1ee8e0808180c23c4/research/certified-hubbard-holstein-five-site), [seven](https://github.com/jjoshua2/open-problems/tree/746f9db1f524c0623fe3b325e3070d31a1a900d2/research/certified-hubbard-holstein-seven-site), [thermodynamic proof](https://github.com/jjoshua2/open-problems/tree/1ac2aa04799a9043872d8e42582fd2939aea8052/research/certified-hubbard-holstein-lieb-wu-transfer).

**Checks that failed or were skipped:** two low-slack roundoff residuals rejected and guarded margin increased; discarded float constant branch replaced by exact rational zero. 21 nonimproving six-site proposals excluded. One thermo AP weak case misses, retained k7. Coarse AP seam norm bound retained historically where strictly improved by signed cut. Independent rigorous integral replay byte-identical, separate exact interval spots and diagnostics. No phonon truncation or approximate DMET-as-upper claim.

**Why it worked:** completion square preserves a positive oscillator term and drops it as an inequality; exact infinite electronic model is provably lower than finite open fixed-number block energies, and signed cut correction on AP chain controls the missing seam. This gives genuinely transferable mathematical lower guarantees, not a determination of physical electron–phonon ordering or phase.

**Worth retrying:** if meaningful gap remains, a genuinely tighter phonon-correlation inequality that retains some of the positive oscillator-square term; not further polish of the already accurate Lieb–Wu quadrature.

**Does it replace anything?** Strongest registered finite floors only, old certificates preserved. No QMBL acceptance.
