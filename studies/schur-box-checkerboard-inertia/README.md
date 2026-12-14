# Exact Rational Box Certification for Checkerboard Floor-Slab Stability

Checking a funicular floor slab at isolated parameter points lets a finite sampling grid step over an interior buckling pocket between sample points, while IEEE-754 floating-point eigensolvers can flip the sign of a near-zero mode when the tangent stiffness matrix sits close to a stability boundary.

This companion study certifies the sign structure of the coupled multi-bay tangent stiffness matrix from [`checkerboard.py`](../../checkerboard.py) over entire continuous parameter boxes using exact rational arithmetic (`fractions.Fraction` and arbitrary-precision integers, with zero floats in the certification path). It matches `checkerboard.py`'s `(n_pos, n_zero, n_neg)` eigenvalue-count convention (Sylvester inertia: the number of positive, zero, and negative eigenvalues of a real symmetric matrix) and adds an independent ISO C11 oracle that reproduces the Python replay byte-for-byte.

## Scope and Evidentiary Boundary

Every verdict here applies to the discrete elastic shallow-arch checkerboard model defined in [`checkerboard.py`](../../checkerboard.py) and documented in [`MECHANICS.md`](../../MECHANICS.md). Proving positive definiteness over a continuous box guarantees that the model's exact tangent stiffness matrix has no zero or negative eigenvalue anywhere in that box, and that every bay maintains positive arch thrust and positive tie tension. That mathematical certainty covers the model alone; concrete cracking, creep, connection nonlinearities, fire exposure, and construction effects outside the elastic tangent formulation remain separate engineering questions.

## Method

For a given bay loading pattern (1 to 4 bays), the rational stiffness matrix $K(x)$ in `checkerboard.py` depends on geometric, load, and stiffness parameters $x = (x_1, \dots, x_d)$.

1. **Cleared-denominator exact model.** Common strictly positive denominator factors are cleared in exact polynomial arithmetic (`build_cleared_slab_model`) so that $K(x) = N(x) / q(x)$ with $q(x) > 0$ certified over the box, while symmetry factors in 3-bay and 4-bay patterns cancel identically before minor expansion. Scaling by a strictly positive scalar preserves Sylvester inertia at every point.
2. **Bernstein enclosure on leading principal minors.** Each leading principal minor $\Delta_k(x)$ of $N(x)$ is expanded without division by bordering and Faddeev-LeVerrier adjugate updates (`leading_minors`), then transformed into a pure-integer multivariate Bernstein tensor on the box (`bernstein_enclosure`). Because a polynomial's values over a box lie inside the convex hull of its Bernstein coefficients, strictly positive or strictly negative coefficients certify that $\Delta_k(x)$ never vanishes on the box. By Sylvester's criterion and recursive Schur complements (the block elimination step $D - B^\top A^{-1} B$ that preserves eigenvalue sign counts), constant nonzero minor signs fix the exact inertia triple `(n_pos, 0, n_neg)` across the entire continuum.
3. **Adaptive bisection, exact wall division, and honest fallback.** If any minor's Bernstein hull brackets zero, the certifier probes corners and midpoints, splits the box round-robin, and returns `BIFURCATION_WITNESS` as soon as two exact rational points in the box exhibit different inertias (each paired with an exact mode vector and Rayleigh quotient). When a rational boundary value $x_0$ is supplied, exact synthetic polynomial division (`divide_wall`) factors out $(x_1 - x_0)$ from $\det N(x)$ and certifies the inertia on the left, on the wall, and on the right in one step. If a box stays unresolved at the depth or subbox cap, it returns `UNRESOLVED` rather than guessing.
4. **Congruence preconditioning for higher-dimensional boxes.** For 4D tolerance boxes where raw leading minors grow rapidly in degree, `certify_slab_box_congruent` computes an exact unimodular congruence matrix $C$ ($\det C = 1$) that diagonalises $N(x_{\mathrm{mid}})$ at the box midpoint, transforms $C^\top N(x) C$, and applies exact Bernstein Gershgorin radii. Because Sylvester's law of inertia guarantees that $C^\top N C$ and $N$ share the exact same eigenvalue signs, strict diagonal dominance over the box certifies constant inertia in a single step without forming high-degree determinants.

## Benchmarks Against Float64 Sampling

All deterministic outcomes are pinned in [`verification_receipt.json`](verification_receipt.json) and cross-checked against naive `numpy.linalg.eigvalsh` sampling via `benchmark.py --report`.

### 1. Interior Buckling Pocket Missed by a Uniform 17-Point Grid

Consider a 4-bay alternating pattern `(1, 0, 1, 0)` on `Slab(span=9, rise=f, shell=120/1000, dead=677/20, live=45, bending=25000, axial=6000000, tie=900000, column=100000, prestress=4000)` over the continuous rise interval `f in [40, 120] mm`:

| Check | Coverage | Result | Runtime |
|---|---|---|---|
| Uniform 5 mm float64 grid (`40, 45, ..., 120 mm`) | 17 discrete points | Every point `(4, 0, 0)`, min eigenvalue `+0.5025` (misses buckling) | `1.1 ms` |
| Exact Schur-box adaptive bisection | Entire `[40, 120] mm` continuum | `BIFURCATION_WITNESS` at `f = 29/400 m` (`72.5 mm`), inertia `(3, 0, 1)` (`2` certified subboxes, `depth = 4`) | `16.2 ms` |
| Exact congruence-preconditioned Bernstein | Entire `[40, 120] mm` continuum | `BIFURCATION_WITNESS` at `f = 29/400 m` (`72.5 mm`), inertia `(3, 0, 1)` (`11` certified subboxes, `depth = 7`) | `81.3 ms` |

### 2. Near-Singular Float64 Sign-Flip Traps

On the 4-bay alternating pattern `(1, 0, 1, 0)` with `live = 2`, `tie = 900000`, `column = 100000`, three exact rational points sit close enough to the stability boundary that float64 eigensolves invert the stability verdict:

| Slab Parameters (`rise`, `dead`) | Exact Rational Inertia | Float64 Assembled `eigvalsh` | Exact $K$ Rounded to Float64 `eigvalsh` | Error Mode |
|---|---|---|---|---|
| `160 mm`, `94540658352371 / 3125000000000` | `(3, 0, 1)` (unstable) | `(4, 0, 0)`, min eig `+1.847e-13` | `(4, 0, 0)`, min eig `+9.920e-14` | False safe (both float paths) |
| `155 mm`, `13876383689149783 / 500000000000000` | `(4, 0, 0)` (stable) | `(3, 0, 1)`, min eig `-4.493e-13` | `(3, 0, 1)`, min eig `-2.598e-13` | False unstable (both float paths) |
| `153 mm`, `13396864865328993 / 500000000000000` | `(3, 0, 1)` (unstable) | `(4, 0, 0)`, min eig `+5.915e-13` | `(3, 0, 1)`, min eig `-1.560e-13` | False safe (float assembly) |

### 3. Exact Wall Crossing, 4D Box Certification, and Sylvester Congruence Null

- **2-bay exact rational wall crossing** (`f = 153 mm`, `live = 0`, `dead in [30, 32]`): synthetic division at `dead = 768007722962 / 24886693125` (`~30.8602 kN/m`) certifies `((2, 0, 0), (1, 1, 0), (1, 0, 1))` across the box in 1 step.
- **4D simultaneous tolerance box** (default `Slab()`, `dead in [8, 10]`, `live in [42, 48]`, `rise in [275, 295] mm`, `bending in [2350, 2550]`): certified `(4, 0, 0)` in `1` subbox (`depth = 0`) in `13.0 ms` via congruence preconditioning.
- **Continuous 2D boxes vs discrete grids:** 4-bay `(dead, live)` box certifies in `4.1 ms`; 4-bay `(rise, live)` box certifies in `20.5 ms` compared with `10.0 ms` for an uncertified 121-point float64 grid.
- **Matched random symmetric-matrix Sylvester congruence null ($P^\top H P$, $\det P = 1$):**
  - Across `100` deterministic trials (`dim = 2..5`, covering positive definite, indefinite, zero-pivot, and singular matrices with $P = L U$), exact rational inertia is invariant on `100/100` trials (`24/24` also cross-checked in 5-way Python/C11 parity).
  - Under ill-conditioned unimodular congruence $P = (L U)^4$ (`24` trials), exact rational arithmetic preserves Sylvester inertia on `24/24` (`100%`), whereas float64 `np.linalg.eigvalsh(P^T H P)` preserves inertia on `10/24` (`41.7%`).
- **Full replay runtime (13 continuous boxes + 3 boundary traps + 24 Sylvester trials):** independent C11 `-O3` oracle completes in `76.0 ms` vs `113.3 ms` in pure Python.

## Independent Verification

- **5-way exact byte parity:** `replay.py` run under `python3 -I -B`, `python3 -I -O -B`, and `python3 -I -B -W error`, together with the standalone ISO C11 oracle (`schur_box_oracle.c`, zero external libraries, zero floats) compiled with `-std=c11 -O3 -Wall -Wextra -Werror` and with `-fsanitize=address,undefined`, all emit the exact same `19,436`-byte canonical JSON with `0` bytes on stderr (`sha256=ec75ac8a9088b33ccbb5740a5db834881d3537ef5caaff3565b55e9cd772d470`).
- **Unit and semantic mutation tests:** `test_schur_box.py` runs `35` tests across all three isolated Python modes (`-I -B`, `-I -O -B`, `-I -B -W error`), including `24/24` semantic mutation kills under `-O` and AST guards banning bare `assert`s across the study and floats anywhere in `schur_box.py` or `replay.py`.
- **Canonical receipts and checksums:** `verification_receipt.json` is verified in constant time via `verify_guards.verify_canonical_json_file`, and `SHA256SUMS` covers every study source, test, script, and receipt file.

## Reproduce

```sh
sh studies/schur-box-checkerboard-inertia/check.sh
```

Set `PYTHON` to select an interpreter with SymPy and NumPy (for example `PYTHON=/path/to/venv/bin/python3 sh studies/schur-box-checkerboard-inertia/check.sh`).
