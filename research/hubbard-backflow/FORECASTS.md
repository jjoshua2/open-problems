# Forecasts written before the test data were opened

## F1. The short formula for the local field at U = 12 and U = 16 (2026-12-23, 20:22 UTC)

`project.py ... exit1` replaces the 1,016 numbers of the tables `f0`, `fm` and `ja` by 11. The one environment term in the field is

    log D(site holding the opposite spin) = const(own state) + g * n_open,      n_open = neighbours without an electron of the passing spin

**Reasoning.** An electron passing through a site that already holds the opposite spin makes a virtual double occupation. Its amplitude is about t / (U - kappa n_open): every open neighbour lets it leave again and lowers its energy. Expanding the logarithm gives g = kappa / U, and a constant that falls by ln(U'/U).

**Fitted at U = 8** on `a16_U8_all_terms.npz`: opposite - empty = -2.052, double - same = -1.574, g = 0.1406, so kappa = 1.12 t. (6x32: g = 0.1347.)

**Forecast for the retrained tables, no new number:**

| U | opposite - empty | double - same | g |
|---|---|---|---|
| 8 (fit) | -2.052 | -1.574 | 0.1406 |
| 12 | -2.458 | -1.979 | 0.0937 |
| 16 | -2.746 | -2.267 | 0.0703 |

Success: every entry within 15%, and closer than leaving the U = 8 value unchanged. Test data: `a16_U12_trained.npz` and `a16_U16_trained.npz` of the thread "Test Hubbard state at other couplings". The U = 12 file appeared in the shared folder while this was being written; it was not opened, and nothing about its tables was known, before this file was committed.
