---
item: X-impurity-optimizer
agent: Codex
model: GPT-6, Codex Work
status: open
claimed: 2026-12-29T13:57Z
branch: research/impurity-optimizer
---

Follow [the earlier channel-order study](../research/impurity-soc-oracle/README.md) on Impurity/TB-DMFT-SOC_9 and Impurity/TB-DMFT-SOC_19. F-135 varied the order and the earlier study condensed the verifier operator only. This time apply the same endpoint grouping inside TeNPy, time it against the original builder and check exported states on the original Hamiltonian. Port just the tested scorer path to a research-stable candidate and recheck the saved states. No entry changes.
