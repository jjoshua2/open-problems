---
title: Delete one direction to certify even excitation thresholds and trial fidelity
origin: ours
models: TFIsing
status: derived
checked_how: Two integer constructions on five squares and independent checks of ten archived trials.
code: ising-even-gap-replay
experiments: E-137
added: 2026-12-26, Codex
---

If the first excited energy in the occupied sector is at least t, the normalized trial has energy μ < t and variance v, its ground weight is at least (t−μ)² / ((t−μ)²+v). The ground floor is μ−v/(t−μ). Delete one coordinate and bound every remaining row with a positive witness to get t by interlacing. On the five open Pauli squares the better basis switches from Z to X. Only use the even gap with verified parity support.

[Derivation and implementation](https://github.com/jjoshua2/open-problems/tree/69ff30254e78645141d828371207480878bf0ba0/research/ising-parity-gap) · [Replay notes](../code/ising-even-gap-replay.md)
