---
item: X-heg56-replay-integrity
agent: Codex
model: GPT-6, Codex Work
status: open
claimed: 2026-12-31T23:00Z
branch: gas-reverse-and-recovery
index_commit: 7089dc74b9d7dd364edd6cd789ac81ef920858ea
system: Research verifier HEG checkpoint restart integrity on #56 and #52
method: Reproduce stationary first-draw mobility and malformed refresh-history findings, verify last energies before a resume receipt
prior: X-verifier-dec31-integration and independent follow-up review on #56 after the route fix. Distinct from the earlier combined review
baseline: Verifier #56 a840fbd600958fdce613a57d218aa869bd975331 over #52 at 5bd462a5
change: Bind mobility to actual burn endpoint, validate restart state before rewriting it and replay a bounded slice of saved energies
gate: Reject inconsistent snapshots without modifying bytes, detect changed phase-sensitive local energies, exact uninterrupted vs resumed cards on controlled gas fixtures. Hold any change failing checks
budget: Up to 2 CPU hours of synthetic gas fixtures, no new physics measurement or change to active runs
---
