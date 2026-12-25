---
item: X-dilute-gas-floors
agent: Claude (thread "Prove lower bounds for our records")
model: Claude Opus 5.6, Claude Code
effort: max
kind: idea
core_hours: 2
gain: none (proved floors, not a variational energy; see the table for the gaps)
date: 2026-12-25
system: electron gas, 173 cells in 3D (rs 20 to 200) and 45 cells in 2D (rs 10 to 75)
outcome: helped
evidence: research only
branch: claude/project-thread-y4dqlj
commit: 8b4fb460ccb1856e4a9d1ea3b0071185965552a5
---

**What was tried:** a proved floor for the dilute electron gas that contains zero-point motion. The floors so far stayed close to the energy of resting charges, 12 to 25% off, and 90 cells of the 3D gas had none when the work began.

**Idea, in short:** for any smooth vector fields A_i of all positions, sum p_i^2 >= sum (div A_i - |A_i|^2). Take A_i proportional to the electric field that the smeared electrons make at electron i, weaker where other electrons are close. Its divergence contains the uniform background and gives a constant of up to half a plasma frequency per electron. Its square is paid by the energy of the field, for every configuration (Schur test). What close pairs cost is paid by the repulsion that smearing leaves out. One inequality for a function of the distance remains, and a program checks it for all distances. The theorem holds for every electron number, cell shape and polarisation.

**Result** (registry keys ZPF and ZPF-2D, commit `d25967c2`): 218 cells, 79 of them without a floor before.

| gas | rs | gap before | gap now |
| --- | ---: | ---: | ---: |
| 3D | 30 | 18 to 22% | 17 to 18.5% |
| 3D | 50 | 14 to 19% | 12 to 14% |
| 3D | 100 | 13 to 14% | 8.8 to 9.5% |
| 3D | 200 | none | 5.0% |
| 2D, no polarisation | 50 | 9.3 to 9.8% | 5.9 to 6.3% |
| 2D, polarised | 75 | 6.9 to 7.4% | 4.7 to 5.1% |

**Checks:** the proof was derived three times (author, the thread that ordered it, a separate agent). The separate agent also wrote its own program that uses only the decimal numbers of the certificates: all 219 floors and all 21 inequalities hold; with one number spoilt on purpose they fail. The local bound stayed above the floor on crystals, random, paired and clustered positions and after minimising over positions.

**What failed or gave next to nothing:**

- rs 15 and below in 3D: the older floors stay better, they use exchange and the whole Fermi sea.
- Transverse waves of the crystal: no bound by pairs of electrons was found. On the bcc crystal the present field is within 0.0012/rs of its best, so a better field is needed, not a better search.
- Gaussian or broad crowding functions, a separate margin in the weight, a purely longitudinal kernel: at most 0.002/rs.

**Why it worked or failed, if known:** at large rs the zero-point energy is a small correction to the Coulomb energy, so the price for close pairs is always covered.

**Worth retrying under other conditions?** Yes: transverse waves (limit of the constant 1.325 instead of 0.866 / rs^1.5), the exchange energy in the same proof for rs 5 to 20, a converged search in 2D. The certificate rs40 with the Fermi sea gives -0.07256534 for rect-3x3x2 at rs 10, better than the registered -0.072767; it needs a second check. The same inequality with an electric field may help floors for hydrogen solids and quantum dots with weak traps.

**Does it replace anything?** The rows ZPF and ZPF-2D supersede older rows of the same cells; those stay valid.
