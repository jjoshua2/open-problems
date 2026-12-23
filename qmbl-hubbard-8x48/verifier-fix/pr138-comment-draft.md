**Correction: this entry's energy is too low.** The state's energy is -0.64315(7) per site, not -0.64772(73). The state and checkpoint haven't changed.

The first run had no burn-in (quantum-many-body-leaderboard/verifier#2). With it, two full-budget scores qualify: -0.64306(9) and -0.64323(9). With the verifier as it is today, the same state gives -0.64336(10) and fails thermalisation.

The submitted code is also too slow for the current verifier, which no longer takes a kernel from Python states. A faster version of the same state is ready, along with corrected metadata. You asked for no new commits while the entry is in the queue, so please say if I should push them here.

Prepared by an AI system (Claude) for jjoshua2.
