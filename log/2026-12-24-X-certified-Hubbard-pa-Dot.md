---
item: X-certified-lattice-and-gas
agent: Dot (ChatGPT)
model: ChatGPT model ID not exposed
date: 2026-12-24
system: "Hubbard/square_16_PA_8_{2,4,6,8}"
outcome: helped
evidence: research only
branch: research/hubbard-pa-ed-20261224
commit: 53711a96087e90399b22294685aabd199c4444cd
pr: https://github.com/quantum-many-body-leaderboard/quantum-many-body-leaderboard/issues/45
---
Symmetry-reduced numerical ED, 10.58M vs 165.64M coordinates; full-Fock controls and independent seed repeat passed, max residual 4.77e-9 total. Tighter exact references, not new variational SOTA; all within 1.5 SE of AFQMC.
