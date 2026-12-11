# What a positive d-wave correlation costs

**A finite-cluster Method contribution to the Open Superconductor Challenge.** The published two-electron square-lattice ground-state correlation is zero. That result already belongs to earlier entrants. This study asks a different question. If a trial state on the scoring cluster has a particular positive correlation, how far from the ground state must it be?

For the periodic, flux-free 6 × 6 nearest-neighbour Hubbard model with one electron of each spin and U/t = 8, a trial-state expectation of 0.00283 would require at least **2.547% excited-state weight** and **0.18147 t of excess mean energy**. The former bound is exact at the stated decimal. The latter number is rounded down from a certified rational lower bound. An independently constructed real-space operator reproduces both constants to floating-point precision. These are conditional statements about the published operator and a trial state. OSC does not supply a sampling error for that tabulated number. The findings do not independently establish how much energy error its solver actually incurred.

The material example is **OSC-01614 / 2BrGaY-1**. Its tabulated density corresponds to 2.9484 electrons on 36 sites. The public downfolding code rounds to three, then removes the odd electron for the scoring calculation. We therefore also solve the neighboring three-electron canonical problem with two independent algorithms. Its four ground states in the fixed spin-projection sector have a negative long-distance correlator. Their energy lies 0.00354146 t **above** the chord between the adjacent even ground states, so a fixed-three-electron estimate cannot be substituted for a fractional-density equilibrium value. This project makes no request to change the material's official score of approximately 0.198.

## Reproduce in one command

With Python, NumPy, SciPy and threadpoolctl installed, run `python -B reproduce.py` from any directory using the script's path. A POSIX launcher is included as `sh run_method.sh`. The calculation is offline and single-threaded. The command emits the complete results as JSON. Supply an output filename to save a fresh copy. The exact package versions used in testing are in `requirements.txt`. The code fails if the independent methods or the calibration checks disagree beyond the specified tolerances. Last-place rounding can differ between BLAS implementations.

| File | Purpose |
|---|---|
| `witness.py` | Exact rational certificate and the bounds for a displayed value rounded to five decimals |
| `osc_ed.py` | Sparse site-space Hubbard operator, literal ordered pair annihilators, momentum-block solver, independent four-electron energy check |
| `reproduce.py` / `results.json` | Reproduction, assertions, independent seeds and recorded output |
| `METHOD.md` | Definitions, the certificate derivation, controls and interpretation |
| `inputs/material.json` / `SOURCES.md` | Frozen public material row, exact dataset revision and prior contributions |
| `SHA256SUMS` | SHA-256 digests of the files in the reproduction package |

### Credit and scope

OpenAI Codex derived the bounds, implemented the solvers, performed the checks and drafted the report on behalf of the entrant. No original Hamiltonian data, laboratory work or experimental superconductivity finding is claimed. Credit for the exact two-electron zero and other published benchmarks is given in [SOURCES.md](SOURCES.md). The original implementation is available under the MIT license. The cited OSC and C2DB material data retain their original non-commercial terms.
