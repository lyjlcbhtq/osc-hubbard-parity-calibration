# Finite-cluster calibration

## Observable

Take a periodic 6 × 6 square with real nearest-neighbour hopping t = 1 and repulsive onsite interaction U = 8. There is no flux or disorder. Let R = (3,3). We use the normalization in the organizer's [validation table](https://huggingface.co/datasets/FINAL-Bench/OSC-Superconductor/blob/main/validation/multisize_ED_table_kuku.md). Define

    B_i = (1/2) sum_b g_b (c_{i,up} c_{i+b,down} + c_{i+b,up} c_{i,down})
    O = (1/M) sum_i B_{i+R}^dagger B_i,  M = 36.

The sign g is positive on both x bonds and negative on both y bonds. B equals sqrt(2) times the validation contributor's normalized singlet annihilator. R is its own negative on this torus, so O is Hermitian. We study P = Tr(rho O), averaged over all anchor sites. P may have either sign. A statement for a chosen anchor in a non-translation-invariant state would require an additional assumption.

## Two sharp operator bounds

In the one-up/one-down subspace, total momentum K fixes the other orbital to K−k. Write epsilon(k) = −2(cos(kx)+cos(ky)) and f(k) = 2(cos(kx)−cos(ky)). Direct Fourier transformation gives the blocks

    H_K = diag(epsilon(k) + epsilon(K−k)) + (8/M) 11^T
    v_K(k) = [f(k) + f(K−k)]/(2M)
    O_K = cos(K·R) v_K v_K^T .

The cosine is either +1 or −1. The unique ground state g has K = 0 and square symmetry. The d-wave operator kills g. The exact zero has prior art in OSC [#62](https://huggingface.co/datasets/FINAL-Bench/OSC-Superconductor/discussions/62). Define the excited-state weight p_exc = 1 − ⟨g|rho|g⟩. Since O kills g, every density matrix in this sector obeys

    P ≤ L p_exc
    P ≤ alpha [Tr(rho H) − E0].

Here L is the largest positive block eigenvalue of O. Alpha is the largest generalized Rayleigh ratio of O to H−E0 on the excited subspace. Negative blocks cannot increase either upper bound. Rank one reduces a positive block to L_K = vᵀv and alpha_K = vᵀ(H_K−E0)^+v. Both maxima occur at K=0. L equals exactly 1/9. Alpha is approximately 0.01559455119069872 in reciprocal hopping units. The two optimizing states need not coincide. Each inequality separately can approach equality by mixing the corresponding extremizing state with the ground state. The energy extremizer has P about 0.08892, well above the displayed target.

On this grid every 2 cos(k) is an integer. The ground energy lies between the lowest two distinct free pair energies and solves 1+(8/M) sum_k 1/(2 epsilon(k)−E) = 0. The secular function increases strictly across the chosen bracket. Rational bisection gives a certified upper endpoint for E0. Using this upper endpoint increases alpha_K on the required subspaces. At K=0 the d form factor is orthogonal to the contact term for each denominator, so the formula only uses form-factor-weighted energies above E0. At every nonzero K the minimum free pair energy is at least −7 t. The rank-one inverse there is nonsingular on the complete block. Exact enumeration of the 18 positive blocks gives the rational upper bound for alpha in `results.json`.

For the printed P = 0.00283, this implies p_exc ≥ 0.02547 and E−E0 ≥ 0.18147 t. If we instead assume nearest rounding to five places and use P = 0.002825, the conservative limits become 0.025425 and 0.18115 t. Neither scenario accounts for unknown Monte Carlo errors. At the example material's t = 0.24084 eV the first energy bound is 0.04370 eV **for the finite model**. It is not an experimentally measured energy.

As an independent check we diagonalize the full 1296-state site-basis Hamiltonian, construct each signed Fock-space B_i, and measure the ordinary and generalized eigenvalues from the resulting pair maps. The two calculations share neither Hilbert-space basis nor pair-operator implementation. The site solver verifies that all anchor annihilators kill its ground state.

## Three electrons and the rounding step

The pinned active row has n_band = 0.0819. The downfolding source returns site density 2f in that column. It then uses `Ne = round(n_band*36)` and subtracts `Ne % 2`. The supplied precision is sufficient to fix both integer operations.

We use a fixed spin projection with two up and one down. The first solver explicitly diagonalizes a real-space sparse problem of dimension 22,680. The second constructs 36 separate momentum blocks of dimension 630 each, scatters the up and down momenta by equal and opposite transfers, and evaluates O by a Fourier-space annihilation amplitude. All four ground momenta, (±1,0) and (0,±1) in grid units, are equally weighted. Spin reversal would duplicate them and leave this singlet observable unchanged. Three independent starts in site space reproduce both energy and correlation.

| Quantity on the 6 × 6 model | Result |
|---|---:|
| E2/t | −7.90614614698336 |
| E3/t | −10.8129065690395 |
| E4/t | −13.7267499052449 |
| P at three electrons and U/t = 8 | −0.000166428185873485 |
| P at three electrons and U = 0 | −1/5184 |
| E3 − (E2+E4)/2, in units of t | +0.00354145707467 |

The free three-electron control fills the zero-momentum orbital with two spins and singly occupies one of the four first-shell momenta. Only the remaining d-wave amplitude of magnitude 1/(2M) survives. Its phase at R is −1, yielding −1/5184 for every ground determinant. The normalization is also checked against Ku-ku's 4 × 4 four-electron value P = 0.0120940 (three degenerate states). A matrix-free four-electron 6 × 6 run reproduces the previously published energy independently. The two-electron energies and four-electron benchmark are prior results. The mixed even state beats the canonical three-electron state at the same *mean* particle count. We do not claim which other particle sectors enter a global convex hull or that the thermodynamic limit conditions are similar.

## How to use the result

These bounds can check a reported trial state's energy and correlation **together**. An incompatible pair of results at the same assumptions would flag a normalization, boundary-condition or sampling issue. A positive value alone is compatible with a biased or excited trial state. The odd-particle calculation reports sensitivity to integer sector selection. Neither test predicts a critical temperature, replaces organizer verification, or alters the official leaderboard.
