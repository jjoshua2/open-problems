## Official readback receipts
[
  {
    "w": "0.4",
    "ref": "8f93cdc52874c5da118c520485f6ce9b5d2eda16",
    "sha": "7f6d69d26221c12676462d864f4a884d783a9930",
    "src": {
      "model": "J1J2",
      "lattice": "square",
      "n_sites": 16,
      "boundary": "P",
      "params": {
        "J2": 0.4
      },
      "instance_id": "J1J2/square_16_P_0.4",
      "rows": [
        {
          "energy": -35.2734575,
          "method": "ED",
          "sigma": null,
          "verified": "|reproduced - stored| = 4.72e-8 (relative 1.34e-9); relative 1.34e-9 exceeds 1e-9 only because the stored value has 7 decimals: the difference is within half a unit of its last digit (5.00e-8). Sector total Sz = 0, dimension 12870, 91 Lanczos steps (the file states no residual). The stored value is the source's own ED (varbench@2024-10-22), so two codes agree; a third code, E1's node Lanczos (qmbl-runs/qmbl-verify/out/E1-exact-recompute/results/J1J2__square_16_P_0.4.json), gives -35.27345745284281 (6.89e-13 from the cost run). Also read by VB1-varbench-code-j1j2#55 (scope config: scripts/J1J2/square_16_P_0.4/ed_netket.sh line 4; ed.py L7-10; vmc.py L65-66, L70, L92-98; ham.py L5-25)."
        },
        {
          "energy": -35.2706122,
          "method": "VQE",
          "sigma": null,
          "verified": "Script runs main.py --j2=0.4 --lattice=square4x4 twice (--symmetry=0, then --symmetry=1 continuing from the logged parameters) with the default 2^36 shots (exact to ~4e-6 relative): HeisenbergSquare = sum (sigma.sigma + 1) over 2N NN + J2 x 2N NNN bonds, energy_renorm removed, i.e. Pauli J1-J2 without shift on the square4x4 (4x4 torus), PBC, S^z = 0 singlet; 64 gates = SU2_symmetrized (4 shifts x 16 pairs). The number the program prints is the exact state-vector energy <psi|H P|psi>/<psi|P|psi> of the circuit state (observables.py L196-200, '{:.7f}'), deterministic. Variance 0.0945 within the Bhatia-Davis bound (E-E0)(Emax-E) = 2.278e-1 (ratio 0.415; E0 = the ED row, Emax = 44.8 the ferromagnet). Caveat for reproduction: as committed, the first main.py call ends in AttributeError (optimizers.py L644 'return res.x' on the circuit returned at L300), so '&&' skips the symmetric stage; the value (5d1ebf9 2022-11-11) predates the program. Record note: the 2^14-shot row on this instance (-35.2712652) is lower and is a deterministic energy too (correction proposed on it); if accepted, the best variational bound passes to it. History: entered 5d1ebf9 (2022-11-11, Nikita, 'Add files via upload'); unchanged since; code link added 5285adc (2024-08-12). Holds the instance's best variational bound (is_record)."
        },
        {
          "energy": -35.2712652,
          "method": "VQE",
          "sigma": null
        }
      ]
    }
  },
  {
    "w": "0.4",
    "ref": "main",
    "sha": "7f6d69d26221c12676462d864f4a884d783a9930",
    "src": {
      "model": "J1J2",
      "lattice": "square",
      "n_sites": 16,
      "boundary": "P",
      "params": {
        "J2": 0.4
      },
      "instance_id": "J1J2/square_16_P_0.4",
      "rows": [
        {
          "energy": -35.2734575,
          "method": "ED",
          "sigma": null,
          "verified": "|reproduced - stored| = 4.72e-8 (relative 1.34e-9); relative 1.34e-9 exceeds 1e-9 only because the stored value has 7 decimals: the difference is within half a unit of its last digit (5.00e-8). Sector total Sz = 0, dimension 12870, 91 Lanczos steps (the file states no residual). The stored value is the source's own ED (varbench@2024-10-22), so two codes agree; a third code, E1's node Lanczos (qmbl-runs/qmbl-verify/out/E1-exact-recompute/results/J1J2__square_16_P_0.4.json), gives -35.27345745284281 (6.89e-13 from the cost run). Also read by VB1-varbench-code-j1j2#55 (scope config: scripts/J1J2/square_16_P_0.4/ed_netket.sh line 4; ed.py L7-10; vmc.py L65-66, L70, L92-98; ham.py L5-25)."
        },
        {
          "energy": -35.2706122,
          "method": "VQE",
          "sigma": null,
          "verified": "Script runs main.py --j2=0.4 --lattice=square4x4 twice (--symmetry=0, then --symmetry=1 continuing from the logged parameters) with the default 2^36 shots (exact to ~4e-6 relative): HeisenbergSquare = sum (sigma.sigma + 1) over 2N NN + J2 x 2N NNN bonds, energy_renorm removed, i.e. Pauli J1-J2 without shift on the square4x4 (4x4 torus), PBC, S^z = 0 singlet; 64 gates = SU2_symmetrized (4 shifts x 16 pairs). The number the program prints is the exact state-vector energy <psi|H P|psi>/<psi|P|psi> of the circuit state (observables.py L196-200, '{:.7f}'), deterministic. Variance 0.0945 within the Bhatia-Davis bound (E-E0)(Emax-E) = 2.278e-1 (ratio 0.415; E0 = the ED row, Emax = 44.8 the ferromagnet). Caveat for reproduction: as committed, the first main.py call ends in AttributeError (optimizers.py L644 'return res.x' on the circuit returned at L300), so '&&' skips the symmetric stage; the value (5d1ebf9 2022-11-11) predates the program. Record note: the 2^14-shot row on this instance (-35.2712652) is lower and is a deterministic energy too (correction proposed on it); if accepted, the best variational bound passes to it. History: entered 5d1ebf9 (2022-11-11, Nikita, 'Add files via upload'); unchanged since; code link added 5285adc (2024-08-12). Holds the instance's best variational bound (is_record)."
        },
        {
          "energy": -35.2712652,
          "method": "VQE",
          "sigma": null
        }
      ]
    }
  },
  {
    "w": "0.6",
    "ref": "8f93cdc52874c5da118c520485f6ce9b5d2eda16",
    "sha": "4fe5827d2e6a74d86dbe681bd7d6deb271faffe9",
    "src": {
      "model": "J1J2",
      "lattice": "square",
      "n_sites": 16,
      "boundary": "P",
      "params": {
        "J2": 0.6
      },
      "instance_id": "J1J2/square_16_P_0.6",
      "rows": [
        {
          "energy": -33.6573326,
          "method": "ED",
          "sigma": null,
          "verified": "|reproduced - stored| = 8.96e-9 (relative 2.66e-10); within 1e-9 relative. Sector total Sz = 0, dimension 12870, 121 Lanczos steps (the file states no residual). The stored value is the source's own ED (varbench@2024-10-22), so two codes agree; a third code, E1's node Lanczos (qmbl-runs/qmbl-verify/out/E1-exact-recompute/results/J1J2__square_16_P_0.6.json), gives -33.657332608960274 (5.83e-13 from the cost run). Also read by VB1-varbench-code-j1j2#66 (scope config: scripts/J1J2/square_16_P_0.6/ed_netket.sh line 4; ed.py L7-10; vmc.py L65-66, L70, L92-98; ham.py L5-25)."
        },
        {
          "energy": -33.6522114,
          "method": "VQE",
          "sigma": null,
          "verified": "Script runs main.py --j2=0.6 --lattice=square4x4 twice (--symmetry=0, then --symmetry=1 continuing from the logged parameters) with the default 2^36 shots (exact to ~4e-6 relative): HeisenbergSquare = sum (sigma.sigma + 1) over 2N NN + J2 x 2N NNN bonds, energy_renorm removed, i.e. Pauli J1-J2 without shift on the square4x4 (4x4 torus), PBC, S^z = 0 singlet; 64 gates = SU2_symmetrized (4 shifts x 16 pairs). The number the program prints is the exact state-vector energy <psi|H P|psi>/<psi|P|psi> of the circuit state (observables.py L196-200, '{:.7f}'), deterministic. Variance 0.1508 within the Bhatia-Davis bound (E-E0)(Emax-E) = 4.345e-1 (ratio 0.347; E0 = the ED row, Emax = 51.2 the ferromagnet). Caveat for reproduction: as committed, the first main.py call ends in AttributeError (optimizers.py L644 'return res.x' on the circuit returned at L300), so '&&' skips the symmetric stage; the value (5d1ebf9 2022-11-11) predates the program. History: entered 5d1ebf9 (2022-11-11, Nikita, 'Add files via upload'); unchanged since; code link added 5285adc (2024-08-12). Holds the instance's best variational bound (is_record)."
        },
        {
          "energy": -33.6506415,
          "method": "VQE",
          "sigma": null
        },
        {
          "energy": -33.1328,
          "method": "cluster update",
          "sigma": 0.096,
          "verified": "Table I, row J2 = 0.60, column L=4 | Energy per site in S.S units; the table's own L = 4 and L = 6 ED columns equal QMBL's exact rows. The finite-size values are extrapolated linearly in 1/Dc^2 (text), so they are not upper bounds."
        }
      ]
    }
  },
  {
    "w": "0.6",
    "ref": "main",
    "sha": "4fe5827d2e6a74d86dbe681bd7d6deb271faffe9",
    "src": {
      "model": "J1J2",
      "lattice": "square",
      "n_sites": 16,
      "boundary": "P",
      "params": {
        "J2": 0.6
      },
      "instance_id": "J1J2/square_16_P_0.6",
      "rows": [
        {
          "energy": -33.6573326,
          "method": "ED",
          "sigma": null,
          "verified": "|reproduced - stored| = 8.96e-9 (relative 2.66e-10); within 1e-9 relative. Sector total Sz = 0, dimension 12870, 121 Lanczos steps (the file states no residual). The stored value is the source's own ED (varbench@2024-10-22), so two codes agree; a third code, E1's node Lanczos (qmbl-runs/qmbl-verify/out/E1-exact-recompute/results/J1J2__square_16_P_0.6.json), gives -33.657332608960274 (5.83e-13 from the cost run). Also read by VB1-varbench-code-j1j2#66 (scope config: scripts/J1J2/square_16_P_0.6/ed_netket.sh line 4; ed.py L7-10; vmc.py L65-66, L70, L92-98; ham.py L5-25)."
        },
        {
          "energy": -33.6522114,
          "method": "VQE",
          "sigma": null,
          "verified": "Script runs main.py --j2=0.6 --lattice=square4x4 twice (--symmetry=0, then --symmetry=1 continuing from the logged parameters) with the default 2^36 shots (exact to ~4e-6 relative): HeisenbergSquare = sum (sigma.sigma + 1) over 2N NN + J2 x 2N NNN bonds, energy_renorm removed, i.e. Pauli J1-J2 without shift on the square4x4 (4x4 torus), PBC, S^z = 0 singlet; 64 gates = SU2_symmetrized (4 shifts x 16 pairs). The number the program prints is the exact state-vector energy <psi|H P|psi>/<psi|P|psi> of the circuit state (observables.py L196-200, '{:.7f}'), deterministic. Variance 0.1508 within the Bhatia-Davis bound (E-E0)(Emax-E) = 4.345e-1 (ratio 0.347; E0 = the ED row, Emax = 51.2 the ferromagnet). Caveat for reproduction: as committed, the first main.py call ends in AttributeError (optimizers.py L644 'return res.x' on the circuit returned at L300), so '&&' skips the symmetric stage; the value (5d1ebf9 2022-11-11) predates the program. History: entered 5d1ebf9 (2022-11-11, Nikita, 'Add files via upload'); unchanged since; code link added 5285adc (2024-08-12). Holds the instance's best variational bound (is_record)."
        },
        {
          "energy": -33.6506415,
          "method": "VQE",
          "sigma": null
        },
        {
          "energy": -33.1328,
          "method": "cluster update",
          "sigma": 0.096,
          "verified": "Table I, row J2 = 0.60, column L=4 | Energy per site in S.S units; the table's own L = 4 and L = 6 ED columns equal QMBL's exact rows. The finite-size values are extrapolated linearly in 1/Dc^2 (text), so they are not upper bounds."
        }
      ]
    }
  }
]
## Alternate reconstruction and full spin checks
{
  "blockAudit": [
    {
      "t": 0,
      "k": 0,
      "f": 0,
      "r": 0,
      "n": 199,
      "orbitSizeSum": 12870
    },
    {
      "t": 1,
      "k": 0,
      "f": 0,
      "r": 1,
      "n": 75,
      "orbitSizeSum": 8256
    },
    {
      "t": 2,
      "k": 0,
      "f": 0,
      "r": 2,
      "n": 75,
      "orbitSizeSum": 8256
    },
    {
      "t": 3,
      "k": 0,
      "f": 0,
      "r": 3,
      "n": 92,
      "orbitSizeSum": 9272
    },
    {
      "t": 4,
      "k": 0,
      "f": 1,
      "r": 0,
      "n": 84,
      "orbitSizeSum": 8672
    },
    {
      "t": 5,
      "k": 0,
      "f": 1,
      "r": 1,
      "n": 108,
      "orbitSizeSum": 9968
    },
    {
      "t": 6,
      "k": 0,
      "f": 1,
      "r": 2,
      "n": 108,
      "orbitSizeSum": 9968
    },
    {
      "t": 7,
      "k": 0,
      "f": 1,
      "r": 3,
      "n": 81,
      "orbitSizeSum": 8512
    },
    {
      "t": 8,
      "k": 1,
      "f": 0,
      "r": 0,
      "n": 206,
      "orbitSizeSum": 11448
    },
    {
      "t": 9,
      "k": 1,
      "f": 0,
      "r": 1,
      "n": 186,
      "orbitSizeSum": 10832
    },
    {
      "t": 10,
      "k": 1,
      "f": 1,
      "r": 0,
      "n": 230,
      "orbitSizeSum": 11956
    },
    {
      "t": 11,
      "k": 1,
      "f": 1,
      "r": 1,
      "n": 178,
      "orbitSizeSum": 10592
    },
    {
      "t": 12,
      "k": 2,
      "f": 0,
      "r": 0,
      "n": 131,
      "orbitSizeSum": 10488
    },
    {
      "t": 13,
      "k": 2,
      "f": 0,
      "r": 1,
      "n": 132,
      "orbitSizeSum": 10560
    },
    {
      "t": 14,
      "k": 2,
      "f": 0,
      "r": 2,
      "n": 94,
      "orbitSizeSum": 9272
    },
    {
      "t": 15,
      "k": 2,
      "f": 0,
      "r": 3,
      "n": 73,
      "orbitSizeSum": 8256
    },
    {
      "t": 16,
      "k": 2,
      "f": 1,
      "r": 0,
      "n": 122,
      "orbitSizeSum": 10306
    },
    {
      "t": 17,
      "k": 2,
      "f": 1,
      "r": 1,
      "n": 75,
      "orbitSizeSum": 8384
    },
    {
      "t": 18,
      "k": 2,
      "f": 1,
      "r": 2,
      "n": 97,
      "orbitSizeSum": 9312
    },
    {
      "t": 19,
      "k": 2,
      "f": 1,
      "r": 3,
      "n": 92,
      "orbitSizeSum": 9168
    },
    {
      "t": 20,
      "k": 5,
      "f": 0,
      "r": 0,
      "n": 204,
      "orbitSizeSum": 12256
    },
    {
      "t": 21,
      "k": 5,
      "f": 0,
      "r": 1,
      "n": 188,
      "orbitSizeSum": 11720
    },
    {
      "t": 22,
      "k": 5,
      "f": 1,
      "r": 0,
      "n": 214,
      "orbitSizeSum": 12500
    },
    {
      "t": 23,
      "k": 5,
      "f": 1,
      "r": 1,
      "n": 194,
      "orbitSizeSum": 11936
    },
    {
      "t": 24,
      "k": 6,
      "f": 0,
      "r": 0,
      "n": 206,
      "orbitSizeSum": 11448
    },
    {
      "t": 25,
      "k": 6,
      "f": 0,
      "r": 1,
      "n": 186,
      "orbitSizeSum": 10832
    },
    {
      "t": 26,
      "k": 6,
      "f": 1,
      "r": 0,
      "n": 230,
      "orbitSizeSum": 11956
    },
    {
      "t": 27,
      "k": 6,
      "f": 1,
      "r": 1,
      "n": 178,
      "orbitSizeSum": 10592
    },
    {
      "t": 28,
      "k": 10,
      "f": 0,
      "r": 0,
      "n": 112,
      "orbitSizeSum": 9840
    },
    {
      "t": 29,
      "k": 10,
      "f": 0,
      "r": 1,
      "n": 113,
      "orbitSizeSum": 9936
    },
    {
      "t": 30,
      "k": 10,
      "f": 0,
      "r": 2,
      "n": 113,
      "orbitSizeSum": 9936
    },
    {
      "t": 31,
      "k": 10,
      "f": 0,
      "r": 3,
      "n": 92,
      "orbitSizeSum": 8888
    },
    {
      "t": 32,
      "k": 10,
      "f": 1,
      "r": 0,
      "n": 133,
      "orbitSizeSum": 10690
    },
    {
      "t": 33,
      "k": 10,
      "f": 1,
      "r": 1,
      "n": 86,
      "orbitSizeSum": 8912
    },
    {
      "t": 34,
      "k": 10,
      "f": 1,
      "r": 2,
      "n": 86,
      "orbitSizeSum": 8912
    },
    {
      "t": 35,
      "k": 10,
      "f": 1,
      "r": 3,
      "n": 81,
      "orbitSizeSum": 8640
    }
  ],
  "entryChecks": 124941960,
  "allCount": 365342,
  "spinChecks": [
    {
      "v": 0.4,
      "name": "ground",
      "S": 0,
      "swap": 1,
      "cs": 12870
    },
    {
      "v": 0.6,
      "name": "ground",
      "S": 0,
      "swap": 1,
      "cs": 12870
    },
    {
      "v": 0.6,
      "name": "first",
      "S": 0,
      "swap": -1,
      "cs": 12870
    },
    {
      "v": 0.4,
      "name": "first",
      "S": 1,
      "swap": 1,
      "cs": 12870
    }
  ]
}
## Active registry comparison and prior proof
# Exact finite square J1-J2 ground-state observables and correlation signs (25 Dec 2026)

Official QMBL periodic square spin-1/2 Hamiltonians, source pin 8f93cdc52874c5da118c520485f6ce9b5d2eda16. Energies use S·S (raw catalogue Pauli units are four times this).

* 16 sites: independent audit of all six couplings (0.4, 0.48, 0.5, 0.52, 0.55, 0.6). Every Mz=0 block (32 characters, dimension sum 12870) is checked using an exact positive rank-one lift and variational trial. The unique full SU(2) singlet, nonzero finite spectral gap and rigorous expectation intervals follow; the two competing magnetic structure factors and dimer variance change across the frustration region. This is a finite calibration, not a new exact energy reference or bulk phase claim.
* 64 sites: explicit correlated-block Rayleigh upper at j=0.4 and the independently reproduced, credited Claude SOS-W lower at j=0.55 prove Cdiag >= 0.0068012649. An independent integer contraction of the diagonal-sublattice product upper at j=0.9 and 1, with the credited same-geometry lower at j=0.65 and 0.7, gives Cdiag <= -0.0038218720 and <= -0.0224801048, respectively.
* Cdiag = sum of all 2N diagonal-bond S_i·S_j expectations / (6N). Bounds apply to every ground state and do not assume differentiability; after symmetry averaging this is the mean single-axis diagonal correlation. By concavity the sign reverses, possibly by a jump, but the thermodynamic phase or exact transition point is not identified. Trial energies do not beat the strongest reported DMRG.

The original manifests, complete exact scripts, logs, alternative contractions, official pinned JSONs and failed screens are retained. Use the corrected 16-site manifest (exact norm strings from fresh replay; all fractions and proof margins unchanged) rather than rounded original metadata. Independent audit: `independent-audit.tar.gz`, SHA256 8edba5991e5aef401b5bcbadc22f465df176d42e031c957c95c877b2ca606242. Run the Python replay scripts (NumPy/SciPy, single BLAS thread, ordinary Python not -O). The lower-bound dependencies and original proof credits are in the manifests; existing exact finite lower registry not overwritten. No leaderboard submission or accepted record is claimed.

