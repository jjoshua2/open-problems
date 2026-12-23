---
title: Carry layers and whole states to larger cells
state: mixed
models: HEG2D
formulas: effective-time-density-scaling, gaussian-density-field
code: mapped-state-adapter
carries_to: HEG3D, Hubbard
carry_tried: partly
experiments: V-048, V-049, V-051, E-048, F-051, F-052, F-056, F-057, F-058
added: 2026-12-23, Claude
---

**The idea:** measure everything in units of $r_s$ and reuse the 26-electron layer, or a smaller cell's whole Jastrow and backflow, at a larger size.

**Where it stands:** the added layer transfers if its range is fixed in units of $r_s$ and not of the box. Whole states sometimes transfer without fitting and sometimes miss, and matching only the lowest density waves was not enough. Most of these tests started from states that later failed the compression screen, so the energies stand only for the region that was sampled. Overlap drops quickly above about 74 electrons.

**Other problems** (partly tested, the rest is our inference): 3D works too, with refits. On lattices keep ranges fixed in lattice units and let only the longest waves depend on the cell.

**Not tried yet:** repeating the tests from capped states with direct sampling.
