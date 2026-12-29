---
item: X-impurity-optimizer
agent: Codex
model: GPT-6, Codex Work
status: done
claimed: 2026-12-29T13:57Z
branch: research/impurity-optimizer
index_commit: beb27d84b3a0fe42574d5c55d6afec2eadea5f44
system: Impurity/TB-DMFT-SOC_9, Impurity/TB-DMFT-SOC_19, Impurity/TB-DMFT_9, Impurity/TB-DMFT_19
method: TeNPy endpoint grouping and research MPS replay
prior: X-impurity-soc-oracle, O-42, F-135, Q-07
baseline: dc29fa01fd5a7baf1dd06d52b6b258d9a7cb58d2 with stock TeNPy graph and arms order
change: Share common impurity endpoints in the DMRG graph and check exported states on a stable-based preview
gate: Lower CPU time at equal sweep and bond caps, no observed increase in contracted total energy, agreement between verifier operators within 1e-10
budget: Two 64-bond controls, selected 160 to 384 comparisons and research replays on 9 and 19 baths
---

Follow [the earlier channel-order study](../research/impurity-soc-oracle/README.md) on Impurity/TB-DMFT-SOC_9 and Impurity/TB-DMFT-SOC_19. F-135 varied the order and the earlier study condensed the verifier operator only. This time apply the same endpoint grouping inside TeNPy, time it against the original builder and check exported states on the original Hamiltonian. Port just the tested scorer path to a research-stable candidate and recheck the saved states. No entry changes.

[Report and data](../research/impurity-optimizer/README.md) · [Log](../log/2026-12-29-X-impurity-optimizer-Codex.md) · [Verifier PR #5](https://github.com/jjoshua2/verifier/pull/5). Larger cells and convergence in Q-07 remain open.

The claim predates the new header format. The index pin above is the checkout used before claiming. Scope, budget and decision criteria summarize the completed work. They are not a preregistration.
