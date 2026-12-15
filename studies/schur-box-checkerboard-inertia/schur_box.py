"""Exact rational Bernstein and Schur-box inertia certification for funicular slabs.

Zero floating-point operations in any certification path (pure ``fractions.Fraction``
and exact arbitrary-precision integers). Zero bare ``assert`` statements so all guards
remain active under ``python3 -I -O -B``.

Inertia triples use the ``checkerboard.Modes`` convention ``(n_pos, n_zero, n_neg)``.
Note that ``Foundation-0/spectral-inertia`` orders triples as ``(+, -, 0)``; all public
functions here emit ``(n_pos, n_zero, n_neg)`` to match ``checkerboard.py``.

Core certified mechanisms:
1. Exact cleared-denominator polynomial representation of ``checkerboard.evaluate``
   tangent stiffness ``K(theta) = P(theta) / Delta(theta)`` with strictly positive
   denominator ``Delta(theta) > 0`` and cleared arch-thrust / tie-tension polynomials.
2. Exact leading principal minors via bordering characteristic polynomials (no
   intermediate divisions) paired with pure-integer multivariate Bernstein convex-hull
   enclosures and deterministic adaptive bisection (``schur_box_certify`` /
   ``certify_slab_box``), plus exact synthetic wall division across rational walls.
3. Exact diagonal-congruence preconditioned Bernstein-Gershgorin certification
   (``certify_slab_box_congruent``) for high-dimensional simultaneous tolerance boxes
   and independent cross-verification.
"""

from __future__ import annotations

from dataclasses import dataclass, replace
from fractions import Fraction as Q
import math
from pathlib import Path
import sys
from typing import Mapping, Sequence

ROOT = Path(__file__).resolve().parents[2]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from checkerboard import Case, Modes, Slab, evaluate, inertia as checkerboard_inertia


PARAM_ORDER: tuple[str, ...] = (
    "dead",
    "live",
    "rise",
    "bending",
    "column",
    "tie",
    "axial",
    "span",
    "prestress",
)
_NONZERO_FIELDS = frozenset({"dead", "rise", "bending", "axial", "tie", "span", "prestress"})
_STIFFNESS_DENOM_FIELDS = frozenset({"axial", "tie", "column", "span"})

CHECKERBOARD_PATTERNS: tuple[tuple[int, ...], ...] = (
    (1,),
    (1, 0),
    (0, 1),
    (1, 0, 1),
    (0, 1, 0),
    (1, 0, 1, 0),
    (0, 1, 0, 1),
)


class CertError(ValueError):
    """Fail-closed validation or certification error."""

    def __init__(self, code: str, message: str) -> None:
        super().__init__(f"[{code}] {message}")
        self.code = code
        self.message = message


def require_cert(condition: bool, code: str, message: str) -> None:
    """Runtime guard immune to ``python3 -O`` stripping."""
    if not condition:
        raise CertError(code, message)


def exact_q(value: int | Q) -> Q:
    """Require an exact ``int`` (excluding ``bool``) or ``Fraction``."""
    if type(value) not in (int, Q):
        raise CertError("EXACT_Q", f"expected int or Fraction, got {type(value).__name__}")
    return Q(value)


def exact_int(value: int, *, min_value: int | None = None, max_value: int | None = None) -> int:
    """Require an exact ``int`` (excluding ``bool``) within optional bounds."""
    if type(value) is not int:
        raise CertError("EXACT_INT", f"expected int, got {type(value).__name__}")
    if min_value is not None and value < min_value:
        raise CertError("EXACT_INT_RANGE", f"integer {value} < {min_value}")
    if max_value is not None and value > max_value:
        raise CertError("EXACT_INT_RANGE", f"integer {value} > {max_value}")
    return value


def validate_pattern(pattern: Sequence[int]) -> tuple[int, ...]:
    """Validate a 1-to-4 bay binary loading pattern matching ``checkerboard.evaluate``."""
    if type(pattern) is not tuple or not 1 <= len(pattern) <= 4 or any(
        type(bit) is not int or bit not in (0, 1) for bit in pattern
    ):
        raise CertError("BAD_PATTERN", "expected tuple of 1 to 4 binary ints (0 or 1)")
    return pattern


@dataclass(frozen=True)
class QInterval:
    """Exact closed rational interval ``[lo, hi]`` with ``lo <= hi``."""

    lo: Q
    hi: Q

    def __post_init__(self) -> None:
        lo = exact_q(self.lo)
        hi = exact_q(self.hi)
        require_cert(lo <= hi, "INTERVAL_ORDER", f"interval endpoints out of order: {lo} > {hi}")
        object.__setattr__(self, "lo", lo)
        object.__setattr__(self, "hi", hi)

    def mid(self) -> Q:
        return (self.lo + self.hi) / 2

    def width(self) -> Q:
        return self.hi - self.lo

    def contains_zero(self) -> bool:
        return self.lo <= 0 <= self.hi

    def abs_max(self) -> Q:
        a = -self.lo if self.lo < 0 else self.lo
        b = -self.hi if self.hi < 0 else self.hi
        return a if a >= b else b


class Poly:
    """Exact sparse multivariate polynomial over ``Q[x_0, ..., x_{m-1}]``."""

    __slots__ = ("n_vars", "terms")

    def __init__(self, n_vars: int, terms: Mapping[tuple[int, ...], Q | int] | None = None) -> None:
        m = exact_int(n_vars, min_value=1, max_value=12)
        self.n_vars = m
        cleaned: dict[tuple[int, ...], Q] = {}
        if terms:
            for exp, coef in terms.items():
                require_cert(
                    type(exp) is tuple
                    and len(exp) == m
                    and all(type(e) is int and e >= 0 for e in exp),
                    "POLY_EXPONENT",
                    "invalid monomial exponent tuple",
                )
                cq = exact_q(coef)
                if cq:
                    cleaned[exp] = cq
        self.terms: dict[tuple[int, ...], Q] = cleaned

    @staticmethod
    def const(n_vars: int, value: Q | int) -> Poly:
        cq = exact_q(value)
        if not cq:
            return Poly(n_vars)
        return Poly(n_vars, {(0,) * n_vars: cq})

    @staticmethod
    def var(n_vars: int, index: int) -> Poly:
        idx = exact_int(index, min_value=0, max_value=n_vars - 1)
        exp = tuple(1 if k == idx else 0 for k in range(n_vars))
        return Poly(n_vars, {exp: Q(1)})

    def degrees(self) -> tuple[int, ...]:
        degs = [0] * self.n_vars
        for exp in self.terms:
            for k, power in enumerate(exp):
                if power > degs[k]:
                    degs[k] = power
        return tuple(degs)

    def __eq__(self, other: object) -> bool:
        if not isinstance(other, Poly):
            return NotImplemented
        return self.n_vars == other.n_vars and self.terms == other.terms

    def __add__(self, other: Poly | Q | int) -> Poly:
        rhs = other if isinstance(other, Poly) else Poly.const(self.n_vars, other)
        require_cert(self.n_vars == rhs.n_vars, "POLY_NVARS", "variable count mismatch")
        out = dict(self.terms)
        for exp, coef in rhs.terms.items():
            val = out.get(exp, Q(0)) + coef
            if val:
                out[exp] = val
            else:
                out.pop(exp, None)
        return Poly(self.n_vars, out)

    def __radd__(self, other: Q | int) -> Poly:
        return self.__add__(other)

    def __neg__(self) -> Poly:
        return Poly(self.n_vars, {exp: -coef for exp, coef in self.terms.items()})

    def __sub__(self, other: Poly | Q | int) -> Poly:
        rhs = other if isinstance(other, Poly) else Poly.const(self.n_vars, other)
        return self + (-rhs)

    def __rsub__(self, other: Q | int) -> Poly:
        return Poly.const(self.n_vars, other) - self

    def __mul__(self, other: Poly | Q | int) -> Poly:
        if not isinstance(other, Poly):
            cq = exact_q(other)
            if not cq:
                return Poly(self.n_vars)
            return Poly(self.n_vars, {exp: coef * cq for exp, coef in self.terms.items()})
        require_cert(self.n_vars == other.n_vars, "POLY_NVARS", "variable count mismatch")
        if not self.terms or not other.terms:
            return Poly(self.n_vars)
        out: dict[tuple[int, ...], Q] = {}
        for e1, c1 in self.terms.items():
            for e2, c2 in other.terms.items():
                exp = tuple(a + b for a, b in zip(e1, e2))
                val = out.get(exp, Q(0)) + c1 * c2
                if val:
                    out[exp] = val
                else:
                    out.pop(exp, None)
        return Poly(self.n_vars, out)

    def __rmul__(self, other: Q | int) -> Poly:
        return self.__mul__(other)

    def eval_point(self, point: Sequence[Q | int]) -> Q:
        require_cert(len(point) == self.n_vars, "POLY_EVAL_DIM", "point dimension mismatch")
        coords = tuple(exact_q(v) for v in point)
        acc = Q(0)
        for exp, coef in self.terms.items():
            mon = coef
            for val, power in zip(coords, exp):
                if power:
                    mon *= val**power
            acc += mon
        return acc

    def divide_wall(self, wall: Q | int, var_index: int = 0) -> Poly:
        """Exact synthetic division by ``(x_{var_index} - wall)``; fails if remainder != 0."""
        w = exact_q(wall)
        idx = exact_int(var_index, min_value=0, max_value=self.n_vars - 1)
        grouped: dict[tuple[int, ...], dict[int, Q]] = {}
        for exp, coef in self.terms.items():
            rest = exp[:idx] + exp[idx + 1 :]
            grouped.setdefault(rest, {})[exp[idx]] = coef
        quotient: dict[tuple[int, ...], Q] = {}
        for rest, slice_terms in grouped.items():
            carry = Q(0)
            max_deg = max(slice_terms)
            for deg in range(max_deg, 0, -1):
                carry = slice_terms.get(deg, Q(0)) + w * carry
                if carry:
                    exp_q = rest[:idx] + (deg - 1,) + rest[idx:]
                    quotient[exp_q] = carry
            rem = slice_terms.get(0, Q(0)) + w * carry
            require_cert(
                rem == 0,
                "SCHUR_WALL_REMAINDER",
                "determinant does not vanish identically on the specified wall",
            )
        return Poly(self.n_vars, quotient)


def _comb_table(max_n: int) -> list[list[int]]:
    table = [[0] * (max_n + 1) for _ in range(max_n + 1)]
    for i in range(max_n + 1):
        table[i][0] = 1
        table[i][i] = 1
        for j in range(1, i):
            table[i][j] = table[i - 1][j - 1] + table[i - 1][j]
    return table


def _bernstein_scaled_tensor(
    poly: Poly,
    box: Sequence[QInterval],
) -> tuple[list[int], tuple[int, ...], list[int], int, list[list[int]]]:
    """Compute pure-integer scaled multivariate Bernstein coefficients.

    Uses the exact identity ``C(m, j) * (C(j, s) / C(m, s)) = C(m - s, j - s)`` so
    the entire tensor sweep uses pure integer addition and multiplication with zero
    intermediate GCD reductions. Every entry satisfies:

        tensor[j_0, ..., j_{d-1}] = base_den * prod_k C(m_k, j_k) * B[j_0, ..., j_{d-1}]

    with strictly positive ``base_den * prod_k C(m_k, j_k) > 0``.
    """
    d = len(box)
    require_cert(poly.n_vars == d, "BERN_DIM", "polynomial and box dimensions differ")
    if not poly.terms:
        return [0], (0,) * d, [1] * d, 1, [[1]]

    degs = [0] * d
    dp = 1
    for exp, coef in poly.terms.items():
        dp = math.lcm(dp, coef.denominator)
        for k in range(d):
            if exp[k] > degs[k]:
                degs[k] = exp[k]

    max_deg = max(degs)
    comb = _comb_table(max_deg)
    strides = [1] * d
    for k in range(d - 2, -1, -1):
        strides[k] = strides[k + 1] * (degs[k + 1] + 1)
    total = strides[0] * (degs[0] + 1)
    tensor = [0] * total
    for exp, coef in poly.terms.items():
        idx = sum(exp[k] * strides[k] for k in range(d))
        tensor[idx] += coef.numerator * (dp // coef.denominator)

    base_den = dp
    for axis in range(d):
        m = degs[axis]
        if m == 0:
            continue
        iv = box[axis]
        q = math.lcm(iv.lo.denominator, iv.hi.denominator)
        a_int = iv.lo.numerator * (q // iv.lo.denominator)
        b_int = iv.hi.numerator * (q // iv.hi.denominator)
        w_int = b_int - a_int
        base_den *= q**m

        q_pows = [1] * (m + 1)
        a_pows = [1] * (m + 1)
        w_pows = [1] * (m + 1)
        for k in range(1, m + 1):
            q_pows[k] = q_pows[k - 1] * q
            a_pows[k] = a_pows[k - 1] * a_int
            w_pows[k] = w_pows[k - 1] * w_int

        stride = strides[axis]
        block = stride * (m + 1)
        next_tensor = tensor[:]
        for base in range(0, total, block):
            for offset in range(stride):
                vec = [tensor[base + r * stride + offset] for r in range(m + 1)]
                ct = [0] * (m + 1)
                for r in range(m + 1):
                    cr = vec[r]
                    if cr == 0:
                        continue
                    cr_q = cr * q_pows[m - r]
                    for s in range(r + 1):
                        ct[s] += cr_q * comb[r][s] * a_pows[r - s] * w_pows[s]
                for j in range(m + 1):
                    acc = 0
                    for s in range(j + 1):
                        if ct[s]:
                            acc += comb[m - s][j - s] * ct[s]
                    next_tensor[base + j * stride + offset] = acc
        tensor = next_tensor

    return tensor, tuple(degs), strides, base_den, comb


def bernstein_sign(poly: Poly, box: Sequence[QInterval]) -> int:
    """Return ``+1`` if all Bernstein coefficients > 0, ``-1`` if all < 0, else ``0``."""
    tensor, _, _, _, _ = _bernstein_scaled_tensor(poly, box)
    all_pos = True
    all_neg = True
    for val in tensor:
        if val <= 0:
            all_pos = False
        if val >= 0:
            all_neg = False
        if not all_pos and not all_neg:
            return 0
    return 1 if all_pos else (-1 if all_neg else 0)


def bernstein_enclosure(poly: Poly, box: Sequence[QInterval]) -> QInterval:
    """Exact multivariate Bernstein convex-hull enclosure ``[min_b, max_b]`` over ``box``."""
    tensor, degs, strides, base_den, comb = _bernstein_scaled_tensor(poly, box)
    if not poly.terms:
        return QInterval(Q(0), Q(0))
    d = len(box)
    best_lo_n: int | None = None
    best_lo_d = 1
    best_hi_n: int | None = None
    best_hi_d = 1
    for idx, val in enumerate(tensor):
        rem = idx
        c_prod = 1
        for k in range(d):
            jk = rem // strides[k]
            rem %= strides[k]
            c_prod *= comb[degs[k]][jk]
        if best_lo_n is None or val * best_lo_d < best_lo_n * c_prod:
            best_lo_n, best_lo_d = val, c_prod
        if best_hi_n is None or val * best_hi_d > best_hi_n * c_prod:
            best_hi_n, best_hi_d = val, c_prod
    require_cert(best_lo_n is not None and best_hi_n is not None, "BERN_EMPTY", "empty Bernstein tensor")
    return QInterval(Q(best_lo_n, base_den * best_lo_d), Q(best_hi_n, base_den * best_hi_d))


@dataclass(frozen=True)
class PolyMatrix:
    """Exact real symmetric polynomial matrix over ``Q[x_0, ..., x_{m-1}]^{n x n}``."""

    n_vars: int
    entries: tuple[tuple[Poly, ...], ...]

    def __post_init__(self) -> None:
        m = exact_int(self.n_vars, min_value=1, max_value=12)
        rows = tuple(tuple(row) for row in self.entries)
        n = len(rows)
        require_cert(n > 0 and all(len(r) == n for r in rows), "POLYMAT_SHAPE", "expected nonempty square matrix")
        for i in range(n):
            for j in range(n):
                require_cert(
                    isinstance(rows[i][j], Poly) and rows[i][j].n_vars == m,
                    "POLYMAT_ENTRY",
                    "entry must be Poly with matching n_vars",
                )
        for i in range(n):
            for j in range(i + 1, n):
                require_cert(
                    rows[i][j] == rows[j][i],
                    "POLYMAT_SYMMETRY",
                    f"polynomial matrix is not symbolically symmetric at ({i}, {j})",
                )
        object.__setattr__(self, "entries", rows)

    @property
    def dim(self) -> int:
        return len(self.entries)

    def eval_point(self, point: Sequence[Q | int]) -> tuple[tuple[Q, ...], ...]:
        return tuple(
            tuple(entry.eval_point(point) for entry in row)
            for row in self.entries
        )


def leading_minors(matrix: PolyMatrix) -> tuple[Poly, ...]:
    """Compute exact leading principal minors by bordering characteristic polynomials.

    For new row/column ``(u, d)``, ``p_new(t) = (t - d) p(t) - u^T adj(tI - A) u``.
    Requires zero divisions and succeeds even when intermediate blocks are singular.
    """
    m = matrix.n_vars
    zero = Poly(m)
    p = [Poly.const(m, 1)]

    def dot(row: Sequence[Poly], vec: Sequence[Poly]) -> Poly:
        acc = zero
        for a, b in zip(row, vec):
            if a.terms and b.terms:
                acc = acc + a * b
        return acc

    minors: list[Poly] = []
    for k, row in enumerate(matrix.entries):
        q = p + [zero]
        for j, coef in enumerate(p):
            if row[k].terms and coef.terms:
                q[j + 1] = q[j + 1] - row[k] * coef
        leading = matrix.entries[:k]
        u = [r[k] for r in leading]
        v = u
        for j in range(k):
            q[j + 2] = q[j + 2] - dot(row, v)
            if j + 1 < k:
                v = [dot(r, v) + p[j + 1] * b for r, b in zip(leading, u)]
        p = q
        minors.append(-p[-1] if k % 2 == 0 else p[-1])
    return tuple(minors)


def exact_congruence(
    matrix: Sequence[Sequence[Q | int]],
) -> tuple[tuple[tuple[Q, ...], ...], tuple[Q, ...], Modes]:
    """Exact rational symmetric congruence ``C M C^T = diag(d)`` in ``checkerboard`` convention.

    Returns ``(C, diag_pivots, Modes((n_pos, n_zero, n_neg), witness))``.
    """
    a = [[exact_q(x) for x in row] for row in matrix]
    n = len(a)
    require_cert(
        n > 0 and all(len(row) == n for row in a),
        "CONG_SHAPE",
        "expected nonempty square matrix",
    )
    for i in range(n):
        for j in range(i + 1, n):
            require_cert(a[i][j] == a[j][i], "CONG_SYMMETRY", "matrix is not symmetric")

    basis = [[Q(1 if i == j else 0) for i in range(n)] for j in range(n)]
    pivots = [Q(0)] * n
    pos = neg = 0
    negative: tuple[Q, ...] | None = None
    neutral: tuple[Q, ...] | None = None

    for k in range(n):
        if a[k][k] == 0:
            partner = next((j for j in range(k + 1, n) if a[k][j] != 0), None)
            if partner is None:
                neutral = neutral or tuple(basis[k])
                pivots[k] = Q(0)
                continue
            sign = 1 if a[k][partner] * a[partner][partner] >= 0 else -1
            a[k][k] = 2 * sign * a[k][partner] + a[partner][partner]
            for i in range(k + 1, n):
                a[k][i] = a[i][k] = a[k][i] + sign * a[partner][i]
            basis[k] = [x + sign * y for x, y in zip(basis[k], basis[partner])]
        pivot = a[k][k]
        pivots[k] = pivot
        if pivot < 0:
            neg += 1
            negative = negative or tuple(basis[k])
        else:
            pos += 1
        for i in range(k + 1, n):
            if a[k][i] != 0:
                scale = a[k][i] / pivot
                basis[i] = [x - scale * y for x, y in zip(basis[i], basis[k])]
                for j in range(i, n):
                    a[i][j] = a[j][i] = a[i][j] - scale * a[k][j]

    c_mat = tuple(tuple(row) for row in basis)
    modes = Modes((pos, n - pos - neg, neg), negative or neutral)
    return c_mat, tuple(pivots), modes


def quadratic_form(matrix: Sequence[Sequence[Q]], vector: Sequence[Q]) -> Q:
    """Compute exact ``v^T M v`` over ``Q``."""
    acc = Q(0)
    for vi, row in zip(vector, matrix):
        if vi == 0:
            continue
        for vj, entry in zip(vector, row):
            if vj != 0 and entry != 0:
                acc += vi * entry * vj
    return acc


def _inertia_from_minor_signs(signs: Sequence[int]) -> tuple[int, int, int]:
    """Convert strict leading minor signs ``s_1, ..., s_n`` to ``(n_pos, 0, n_neg)``."""
    pos = neg = 0
    previous = 1
    for sign in signs:
        require_cert(sign in (-1, 1), "MINOR_SIGN", "expected strict nonzero sign")
        if sign == previous:
            pos += 1
        else:
            neg += 1
        previous = sign
    return (pos, 0, neg)


@dataclass(frozen=True)
class SchurSingleBoxResult:
    """Single-box exact Schur-Bernstein result in ``(n_pos, n_zero, n_neg)`` order."""

    extrema: tuple[tuple[Q, Q], ...]
    inertias: tuple[tuple[int, int, int], ...]


def schur_box_certify(
    matrix: PolyMatrix,
    bounds: Sequence[tuple[Q | int, Q | int]],
    wall: Q | int | None = None,
    block_size: int = 1,
) -> SchurSingleBoxResult:
    """Certify a single closed box or an exact rational wall crossing at ``x_0 = wall``.

    Direct transfer of ``Foundation-0/spectral-inertia`` ``schur_box.py`` into
    ``checkerboard.py``'s ``(n_pos, n_zero, n_neg)`` inertia convention.
    Raises ``CertError`` if any Bernstein hull contains zero.
    """
    require_cert(isinstance(matrix, PolyMatrix), "SCHUR_MATRIX", "expected PolyMatrix")
    n = matrix.dim
    s = exact_int(block_size, min_value=1, max_value=n)
    require_cert(
        isinstance(bounds, (tuple, list)) and len(bounds) == matrix.n_vars,
        "SCHUR_BOX",
        "one interval required per variable",
    )
    box: list[QInterval] = []
    for pair in bounds:
        require_cert(isinstance(pair, (tuple, list)) and len(pair) == 2, "SCHUR_INTERVAL", "expected (lo, hi)")
        lo, hi = exact_q(pair[0]), exact_q(pair[1])
        require_cert(lo < hi, "SCHUR_WIDTH", "box interval must have positive width")
        box.append(QInterval(lo, hi))

    wall_q: Q | None = None
    if wall is not None:
        wall_q = exact_q(wall)
        require_cert(box[0].lo <= wall_q <= box[0].hi, "SCHUR_WALL_RANGE", "wall outside box[0]")
        require_cert(s < n or n == 1, "SCHUR_BLOCK", "wall crossing needs a final scalar pivot")

    minors = leading_minors(matrix)
    extrema: list[tuple[Q, Q]] = []
    signs: list[int] = []
    for k, det_poly in enumerate(minors, 1):
        if k < s:
            continue
        target = det_poly.divide_wall(wall_q, var_index=0) if (k == n and wall_q is not None) else det_poly
        hull = bernstein_enclosure(target, box)
        require_cert(
            not hull.contains_zero(),
            "SCHUR_INCONCLUSIVE",
            f"Bernstein hull at leading minor order {k} contains zero: [{hull.lo}, {hull.hi}]",
        )
        extrema.append((hull.lo, hull.hi))
        signs.append(1 if hull.lo > 0 else -1)

    pos = neg = 0
    previous = 1
    if s > 1:
        mid_pt = tuple(iv.mid() for iv in box)
        anchor = matrix.eval_point(mid_pt)
        block = tuple(row[:s] for row in anchor[:s])
        block_modes = checkerboard_inertia(block)
        pos, null, neg = block_modes.inertia
        previous = signs.pop(0)
        require_cert(
            null == 0 and previous == (-1) ** neg,
            "SCHUR_ANCHOR",
            "anchor block inertia disagrees with leading determinant sign",
        )

    final_sign = signs.pop() if wall_q is not None else None
    for sign in signs:
        if sign == previous:
            pos += 1
        else:
            neg += 1
        previous = sign

    if final_sign is None:
        return SchurSingleBoxResult(tuple(extrema), ((pos, 0, neg),))

    pos_side = (pos + 1, 0, neg)
    neg_side = (pos, 0, neg + 1)
    left, right = (neg_side, pos_side) if final_sign == previous else (pos_side, neg_side)
    return SchurSingleBoxResult(tuple(extrema), (left, (pos, 1, neg), right))


@dataclass(frozen=True)
class PointWitness:
    """Verified rational point inside the box with exact inertia and optional mode vector."""

    point: tuple[Q, ...]
    inertia: tuple[int, int, int]
    mode_vector: tuple[Q, ...] | None
    rayleigh_numerator: Q | None  # v^T M(point) v


@dataclass(frozen=True)
class AdaptiveBoxResult:
    """Structured verdict for adaptive Schur-box certification over a closed box."""

    status: str  # CERTIFIED_POSITIVE_DEFINITE | CERTIFIED_CONSTANT_INDEFINITE | BIFURCATION_WITNESS | UNRESOLVED
    certified_inertia: tuple[int, int, int] | None
    certified_subboxes: int
    unresolved_subboxes: int
    max_depth_reached: int
    root_minor_extrema: tuple[tuple[Q, Q], ...]
    witnesses: tuple[PointWitness, ...]


def _probe_points(box: Sequence[QInterval]) -> list[tuple[Q, ...]]:
    mid = tuple(iv.mid() for iv in box)
    if len(box) <= 4:
        pts: list[tuple[Q, ...]] = [()]
        for iv in box:
            pts = [p + (iv.lo,) for p in pts] + [p + (iv.hi,) for p in pts]
        return pts + [mid]
    return [tuple(iv.lo for iv in box), tuple(iv.hi for iv in box), mid]


def apply_congruence(
    p_mat: Sequence[Sequence[Q | int]],
    h_mat: Sequence[Sequence[Q | int]],
) -> tuple[tuple[Q, ...], ...]:
    """Compute exact rational congruence ``P^T H P`` for square matrices ``P`` and ``H``."""
    p = [[exact_q(x) for x in row] for row in p_mat]
    h = [[exact_q(x) for x in row] for row in h_mat]
    n = len(h)
    require_cert(
        n > 0 and len(p) == n and all(len(r) == n for r in p) and all(len(r) == n for r in h),
        "CONG_APPLY_SHAPE",
        "P and H must be nonempty square matrices of equal dimension",
    )
    hp = [
        [sum(h[i][k] * p[k][j] for k in range(n)) for j in range(n)]
        for i in range(n)
    ]
    return tuple(
        tuple(sum(p[k][i] * hp[k][j] for k in range(n)) for j in range(n))
        for i in range(n)
    )


def _make_witness(matrix: PolyMatrix, pt: tuple[Q, ...]) -> PointWitness:
    val_mat = matrix.eval_point(pt)
    modes = checkerboard_inertia(val_mat)
    vec = modes.witness
    energy = quadratic_form(val_mat, vec) if vec is not None else None
    if modes.inertia[2] > 0:
        require_cert(
            vec is not None and energy is not None and energy < 0,
            "WITNESS_NEG_CHECK",
            "negative inertia witness failed v^T M v < 0",
        )
    elif modes.inertia[1] > 0:
        require_cert(
            vec is not None and energy == 0 and any(x != 0 for x in vec),
            "WITNESS_NULL_CHECK",
            "neutral inertia witness failed v != 0 and v^T M v == 0",
        )
    return PointWitness(pt, modes.inertia, vec, energy)


def certify_poly_box_adaptive(
    matrix: PolyMatrix,
    bounds: Sequence[tuple[Q | int, Q | int]],
    *,
    max_depth: int = 14,
    max_boxes: int = 512,
    stop_on_bifurcation: bool = True,
    precomputed_minors: tuple[Poly, ...] | None = None,
) -> AdaptiveBoxResult:
    """Certify constant inertia over ``bounds`` via adaptive Schur-Bernstein bisection.

    Deterministic round-robin bisection (axis ``depth % n_vars``) guarantees identical
    subdivision trees across Python and C11 oracles. Never approves a box from corners
    alone: if any subbox reaches ``max_depth`` or ``max_boxes`` with a Bernstein hull
    containing zero and no bifurcation was witnessed, returns ``UNRESOLVED``.
    """
    require_cert(isinstance(matrix, PolyMatrix), "ADAPT_MATRIX", "expected PolyMatrix")
    d_max = exact_int(max_depth, min_value=0, max_value=30)
    b_max = exact_int(max_boxes, min_value=1, max_value=16384)
    require_cert(
        isinstance(bounds, (tuple, list)) and len(bounds) == matrix.n_vars,
        "ADAPT_BOX",
        "one interval required per variable",
    )
    root_box: tuple[QInterval, ...] = tuple(
        QInterval(exact_q(lo), exact_q(hi)) for lo, hi in bounds
    )
    for iv in root_box:
        require_cert(iv.lo < iv.hi, "ADAPT_WIDTH", "box interval must have positive width")

    if precomputed_minors is not None:
        require_cert(
            len(precomputed_minors) == matrix.dim,
            "ADAPT_MINORS_LEN",
            "precomputed_minors length must match matrix dimension",
        )
        minors = precomputed_minors
    else:
        minors = leading_minors(matrix)
    root_extrema = tuple((h.lo, h.hi) for h in (bernstein_enclosure(m, root_box) for m in minors))

    # Fast path: root box certified directly with zero subdivisions.
    root_signs = [1 if lo > 0 else (-1 if hi < 0 else 0) for lo, hi in root_extrema]
    if all(s != 0 for s in root_signs):
        in_triple = _inertia_from_minor_signs(root_signs)
        mid_w = _make_witness(matrix, tuple(iv.mid() for iv in root_box))
        require_cert(
            mid_w.inertia == in_triple,
            "SCHUR_MID_MISMATCH",
            f"midpoint inertia {mid_w.inertia} != minor inertia {in_triple}",
        )
        status = (
            "CERTIFIED_POSITIVE_DEFINITE"
            if in_triple[0] == matrix.dim
            else "CERTIFIED_CONSTANT_INDEFINITE"
        )
        return AdaptiveBoxResult(
            status=status,
            certified_inertia=in_triple,
            certified_subboxes=1,
            unresolved_subboxes=0,
            max_depth_reached=0,
            root_minor_extrema=root_extrema,
            witnesses=(mid_w,),
        )

    # Probe deterministic corners + midpoint first so crossing boxes witness quickly.
    observed: dict[tuple[int, int, int], PointWitness] = {}
    if d_max > 0:
        probe_pts = _probe_points(root_box)
        for pt in probe_pts:
            w = _make_witness(matrix, pt)
            if w.inertia not in observed:
                observed[w.inertia] = w
            if stop_on_bifurcation and (len(observed) > 1 or w.inertia[1] > 0):
                ordered = tuple(observed[k] for k in sorted(observed))
                return AdaptiveBoxResult(
                    status="BIFURCATION_WITNESS",
                    certified_inertia=None,
                    certified_subboxes=0,
                    unresolved_subboxes=1,
                    max_depth_reached=0,
                    root_minor_extrema=root_extrema,
                    witnesses=ordered,
                )

    # Deterministic DFS stack: (subbox, depth)
    stack: list[tuple[tuple[QInterval, ...], int]] = [(root_box, 0)]
    certified_inertias: set[tuple[int, int, int]] = set()
    certified_count = 0
    unresolved_count = 0
    max_depth_seen = 0
    processed = 0
    n_vars = matrix.n_vars

    while stack:
        box, depth = stack.pop()
        if depth > max_depth_seen:
            max_depth_seen = depth
        processed += 1

        signs = [bernstein_sign(minor, box) for minor in minors]
        if all(s != 0 for s in signs):
            in_triple = _inertia_from_minor_signs(signs)
            certified_inertias.add(in_triple)
            certified_count += 1
            if in_triple not in observed:
                mid_w = _make_witness(matrix, tuple(iv.mid() for iv in box))
                require_cert(mid_w.inertia == in_triple, "SCHUR_SUB_MISMATCH", "subbox midpoint inertia mismatch")
                observed[in_triple] = mid_w
            if stop_on_bifurcation and len(observed) > 1:
                ordered = tuple(observed[k] for k in sorted(observed))
                return AdaptiveBoxResult(
                    status="BIFURCATION_WITNESS",
                    certified_inertia=None,
                    certified_subboxes=certified_count,
                    unresolved_subboxes=len(stack) + unresolved_count,
                    max_depth_reached=max_depth_seen,
                    root_minor_extrema=root_extrema,
                    witnesses=ordered,
                )
            continue

        # Check midpoint of uncertified subbox for interior buckling or neutral witness!
        if depth > 0:
            mid_w = _make_witness(matrix, tuple(iv.mid() for iv in box))
            if mid_w.inertia not in observed:
                observed[mid_w.inertia] = mid_w
            if stop_on_bifurcation and (len(observed) > 1 or mid_w.inertia[1] > 0):
                ordered = tuple(observed[k] for k in sorted(observed))
                return AdaptiveBoxResult(
                    status="BIFURCATION_WITNESS",
                    certified_inertia=None,
                    certified_subboxes=certified_count,
                    unresolved_subboxes=len(stack) + unresolved_count + 1,
                    max_depth_reached=max_depth_seen,
                    root_minor_extrema=root_extrema,
                    witnesses=ordered,
                )

        if depth >= d_max or processed + len(stack) >= b_max:
            unresolved_count += 1
            continue

        axis = depth % n_vars
        mid = box[axis].mid()
        left = tuple(QInterval(iv.lo, mid) if i == axis else iv for i, iv in enumerate(box))
        right = tuple(QInterval(mid, iv.hi) if i == axis else iv for i, iv in enumerate(box))
        # Push right first so left is explored first (deterministic DFS).
        stack.append((right, depth + 1))
        stack.append((left, depth + 1))

    ordered_w = tuple(observed[k] for k in sorted(observed))
    if len(observed) > 1 or any(k[1] > 0 for k in observed):
        return AdaptiveBoxResult(
            status="BIFURCATION_WITNESS",
            certified_inertia=None,
            certified_subboxes=certified_count,
            unresolved_subboxes=unresolved_count,
            max_depth_reached=max_depth_seen,
            root_minor_extrema=root_extrema,
            witnesses=ordered_w,
        )

    if unresolved_count == 0 and len(certified_inertias) == 1:
        in_triple = next(iter(certified_inertias))
        status = (
            "CERTIFIED_POSITIVE_DEFINITE"
            if in_triple[0] == matrix.dim
            else "CERTIFIED_CONSTANT_INDEFINITE"
        )
        return AdaptiveBoxResult(
            status=status,
            certified_inertia=in_triple,
            certified_subboxes=certified_count,
            unresolved_subboxes=0,
            max_depth_reached=max_depth_seen,
            root_minor_extrema=root_extrema,
            witnesses=ordered_w,
        )

    return AdaptiveBoxResult(
        status="UNRESOLVED",
        certified_inertia=None,
        certified_subboxes=certified_count,
        unresolved_subboxes=unresolved_count,
        max_depth_reached=max_depth_seen,
        root_minor_extrema=root_extrema,
        witnesses=ordered_w,
    )


# ============================================================================
# Direct integration with aska-physical/funi-floors checkerboard.py
# ============================================================================


@dataclass(frozen=True)
class SlabBox:
    """Continuous rational tolerance box around a ``checkerboard.Slab``."""

    base: Slab
    intervals: Mapping[str, tuple[Q | int, Q | int]]
    var_names: tuple[str, ...] = ()
    bounds: tuple[QInterval, ...] = ()

    def __post_init__(self) -> None:
        require_cert(isinstance(self.base, Slab), "SLABBOX_BASE", "base must be a checkerboard.Slab")
        require_cert(isinstance(self.intervals, Mapping) and len(self.intervals) >= 1,
                     "SLABBOX_EMPTY", "at least one varying parameter interval is required")
        valid = set(PARAM_ORDER)
        for key in self.intervals:
            require_cert(key in valid, "SLABBOX_PARAM", f"unsupported varying slab parameter: {key!r}")

        ordered_names = (
            tuple(self.var_names)
            if self.var_names
            else tuple(name for name in PARAM_ORDER if name in self.intervals)
        )
        require_cert(
            set(ordered_names) == set(self.intervals.keys()) and len(ordered_names) == len(self.intervals),
            "SLABBOX_VAR_NAMES",
            "var_names must be a permutation of intervals keys",
        )
        q_bounds: list[QInterval] = []
        for name in ordered_names:
            pair = self.intervals[name]
            require_cert(isinstance(pair, (tuple, list)) and len(pair) == 2,
                         "SLABBOX_INTERVAL", f"invalid interval for {name}")
            lo, hi = exact_q(pair[0]), exact_q(pair[1])
            require_cert(lo < hi, "SLABBOX_WIDTH", f"interval for {name} must have lo < hi")
            require_cert(lo >= 0, "SLABBOX_NEG", f"interval for {name} must be nonnegative")
            if name in _NONZERO_FIELDS:
                require_cert(lo > 0, "SLABBOX_ZERO", f"interval for {name} must be strictly positive")
            q_bounds.append(QInterval(lo, hi))

        rise_hi = q_bounds[ordered_names.index("rise")].hi if "rise" in ordered_names else self.base.rise
        span_lo = q_bounds[ordered_names.index("span")].lo if "span" in ordered_names else self.base.span
        require_cert(rise_hi * 2 < span_lo, "SLABBOX_SHALLOW", "box violates shallow arch bound 2*rise < span")

        frozen_map = {name: (iv.lo, iv.hi) for name, iv in zip(ordered_names, q_bounds)}
        object.__setattr__(self, "intervals", frozen_map)
        object.__setattr__(self, "var_names", ordered_names)
        object.__setattr__(self, "bounds", tuple(q_bounds))

    def slab_at(self, point: Sequence[Q | int]) -> Slab:
        require_cert(len(point) == len(self.var_names), "SLABBOX_PT_DIM", "point dimension mismatch")
        updates = {name: exact_q(val) for name, val in zip(self.var_names, point)}
        return replace(self.base, **updates)


@dataclass(frozen=True)
class ClearedSlabModel:
    """Exact cleared-denominator polynomial form of ``checkerboard.evaluate`` on ``SlabBox``."""

    slab_box: SlabBox
    pattern: tuple[int, ...]
    tangent_num: PolyMatrix
    tangent_den: Poly
    thrust_nums: tuple[Poly, ...]
    thrust_den: Poly
    tension_nums: tuple[Poly, ...]
    tension_den: Poly


def _apply_bt_poly(vec: Sequence[Poly]) -> list[Poly]:
    return [vec[i] - vec[i + 1] for i in range(len(vec) - 1)]


def _apply_b_poly(x: Sequence[Poly], n: int, n_vars: int) -> list[Poly]:
    if n == 1:
        return [Poly(n_vars)]
    out = [x[0]]
    for i in range(1, n - 1):
        out.append(x[i] - x[i - 1])
    out.append(-x[-1])
    return out


def _tridiag_det_adj_poly(alpha: Poly, gamma: Poly, m: int, n_vars: int) -> tuple[Poly, list[list[Poly]]]:
    """Exact determinant and adjugate of ``alpha * B^T B + gamma * I_m`` for ``m <= 3``."""
    if m == 0:
        return Poly.const(n_vars, 1), []
    d = alpha * 2 + gamma
    if m == 1:
        return d, [[Poly.const(n_vars, 1)]]
    if m == 2:
        det = d * d - alpha * alpha
        return det, [[d, alpha], [alpha, d]]
    if m == 3:
        d2 = d * d
        a2 = alpha * alpha
        da = d * alpha
        det = d * (d2 - a2 * 2)
        adj = [
            [d2 - a2, da, a2],
            [da, d2, da],
            [a2, da, d2 - a2],
        ]
        return det, adj
    raise CertError("TRIDIAG_DIM", f"unsupported tridiagonal dimension {m}")


def _matvec_poly(mat: Sequence[Sequence[Poly]], vec: Sequence[Poly], n_vars: int) -> list[Poly]:
    out: list[Poly] = []
    for row in mat:
        acc = Poly(n_vars)
        for a, b in zip(row, vec):
            if a.terms and b.terms:
                acc = acc + a * b
        out.append(acc)
    return out


def build_cleared_slab_model(slab_box: SlabBox, pattern: tuple[int, ...]) -> ClearedSlabModel:
    """Build exact cleared-denominator polynomial stiffness, thrust and tension models.

    Automatically exploits exact parity symmetry of ``B^T w`` on alternating 3- and
    4-bay checkerboard patterns (and uniform patterns) to cancel orthogonal positive
    factors from ``det(P_1)``, reducing polynomial degree while preserving exact
    rational equality with ``checkerboard.evaluate`` everywhere on the box.
    """
    pat = validate_pattern(pattern)
    n = len(pat)
    m = len(slab_box.var_names)
    idx_map = {name: i for i, name in enumerate(slab_box.var_names)}

    def p_param(name: str) -> Poly:
        if name in idx_map:
            return Poly.var(m, idx_map[name])
        return Poly.const(m, getattr(slab_box.base, name))

    L = p_param("span")
    f = p_param("rise")
    wd = p_param("dead")
    wl = p_param("live")
    EI = p_param("bending")
    EA = p_param("axial")
    EAt = p_param("tie")
    col = p_param("column")
    P_pre = p_param("prestress")

    L2 = L * L
    L3 = L2 * L
    f2 = f * f
    D_arch = f2 * EA * 8 + EI * 15
    beta = EAt * D_arch + EI * EA * 15
    g1 = col * L * D_arch

    w_vec = [wd + wl if bit else wd for bit in pat]
    bt_w = _apply_bt_poly(w_vec)

    if n == 1 or all(not entry.terms for entry in bt_w):
        det1 = Poly.const(m, 1)
        bx_num = [Poly(m) for _ in range(n)]
    elif n == 3 and bt_w[0] == -bt_w[1]:
        # Exact antisymmetric eigenvector (1, -1) of 2x2 P_1 cancels (beta + g1) > 0.
        det1 = beta * 3 + g1
        bx_num = _apply_b_poly(bt_w, n, m)
    elif n == 3 and bt_w[0] == bt_w[1]:
        # Exact symmetric eigenvector (1, 1) cancels (3*beta + g1) > 0.
        det1 = beta + g1
        bx_num = _apply_b_poly(bt_w, n, m)
    elif n == 4 and bt_w[0] == bt_w[2]:
        # Symmetric subspace x_0 == x_2 cancels (2*beta + g1) > 0 from 3x3 P_1.
        d_diag = beta * 2 + g1
        det1 = d_diag * d_diag - beta * beta * 2
        x0 = d_diag * bt_w[0] + beta * bt_w[1]
        x1 = beta * 2 * bt_w[0] + d_diag * bt_w[1]
        bx_num = _apply_b_poly([x0, x1, x0], n, m)
    else:
        det1, adj1 = _tridiag_det_adj_poly(beta, g1, n - 1, m)
        bx_num = _apply_b_poly(_matvec_poly(adj1, bt_w, m), n, m)

    thrust_den = D_arch * det1
    feal2 = f * EA * L2
    thrust_nums = tuple(
        feal2 * (det1 * w_vec[i] - EI * EA * 15 * bx_num[i])
        for i in range(n)
    )
    tension_den = det1
    tension_nums = tuple(
        P_pre * det1 + feal2 * EAt * bx_num[i]
        for i in range(n)
    )

    # Elastic condensation matrix P_2 = (EA + EAt) B^T B + col * L * I_{n-1}.
    det2, adj2 = _tridiag_det_adj_poly(EA + EAt, col * L, n - 1, m)
    span_varies = "span" in idx_map
    p2_varies = bool(_STIFFNESS_DENOM_FIELDS.intersection(slab_box.var_names))

    # Build K_num = tangent_den * K with minimal strictly positive denominator!
    # K = [ (30720*EI + 16384*f^2*EA)/(625*L^3) I - (16384*f^2*EA^2)/(625*L^3*det2) B adj2 B^T ]
    #     - (4352 / (875 * L)) * diag(thrust_num / thrust_den).
    # Common integer denominator of 625 and 875 is 4375 = 7*625 = 5*875.
    if p2_varies:
        det2_factor = det2
        det2_inv_const = Q(1)
    else:
        det2_const = det2.eval_point((Q(0),) * m)
        require_cert(det2_const > 0, "DET2_SIGN", "constant det(P_2) must be positive")
        det2_factor = Poly.const(m, 1)
        det2_inv_const = Q(1) / det2_const

    if span_varies:
        l3_factor = L3
        l2_for_h = L2
        l3_inv_const = Q(1)
        l1_inv_const = Q(1)
    else:
        l_val = slab_box.base.span
        l3_factor = Poly.const(m, 1)
        l2_for_h = Poly.const(m, 1)
        l3_inv_const = Q(1) / (l_val**3)
        l1_inv_const = Q(1) / l_val

    tangent_den = thrust_den * det2_factor * l3_factor * 4375

    # Compute B adj2 B^T columns for each bay j.
    b_adj2_bt_cols: list[list[Poly]] = []
    for j in range(n):
        if n == 1:
            b_adj2_bt_cols.append([Poly(m)])
        else:
            ej = [Poly.const(m, 1 if k == j else 0) for k in range(n)]
            col_j = _apply_b_poly(_matvec_poly(adj2, _apply_bt_poly(ej), m), n, m)
            b_adj2_bt_cols.append(col_j)

    diag_el_num = (EI * 30720 + f2 * EA * 16384) * (7 * l3_inv_const)
    coup_scale = f2 * EA * EA * (16384 * 7 * det2_inv_const * l3_inv_const)
    h_scale = 4352 * 5 * l1_inv_const

    rows: list[tuple[Poly, ...]] = []
    for i in range(n):
        row_polys: list[Poly] = []
        for j in range(n):
            entry = -thrust_den * coup_scale * b_adj2_bt_cols[j][i]
            if i == j:
                entry = (
                    entry
                    + thrust_den * det2_factor * diag_el_num
                    - det2_factor * l2_for_h * thrust_nums[i] * h_scale
                )
            row_polys.append(entry)
        rows.append(tuple(row_polys))

    return ClearedSlabModel(
        slab_box=slab_box,
        pattern=pat,
        tangent_num=PolyMatrix(m, tuple(rows)),
        tangent_den=tangent_den,
        thrust_nums=thrust_nums,
        thrust_den=thrust_den,
        tension_nums=tension_nums,
        tension_den=tension_den,
    )


def _certify_positive_polynomial(
    poly: Poly,
    root_box: tuple[QInterval, ...],
    *,
    max_depth: int,
    max_boxes: int,
) -> tuple[str, tuple[Q, ...] | None, QInterval]:
    """Certify ``poly(x) > 0`` for all real ``x`` in ``root_box`` via Bernstein bisection."""
    root_hull = bernstein_enclosure(poly, root_box)
    if root_hull.lo > 0:
        return "VALID", None, root_hull
    for pt in _probe_points(root_box):
        if poly.eval_point(pt) <= 0:
            return "VIOLATION", pt, root_hull

    stack: list[tuple[tuple[QInterval, ...], int]] = [(root_box, 0)]
    processed = 0
    n_vars = len(root_box)
    while stack:
        box, depth = stack.pop()
        processed += 1
        if bernstein_sign(poly, box) == 1:
            continue
        mid_pt = tuple(iv.mid() for iv in box)
        if poly.eval_point(mid_pt) <= 0:
            return "VIOLATION", mid_pt, root_hull
        if depth >= max_depth or processed + len(stack) >= max_boxes:
            return "UNRESOLVED", None, root_hull
        axis = depth % n_vars
        mid = box[axis].mid()
        left = tuple(QInterval(iv.lo, mid) if i == axis else iv for i, iv in enumerate(box))
        right = tuple(QInterval(mid, iv.hi) if i == axis else iv for i, iv in enumerate(box))
        stack.append((right, depth + 1))
        stack.append((left, depth + 1))
    return "VALID", None, root_hull


@dataclass(frozen=True)
class SlabBoxCertificate:
    """Complete exact-Q box certificate integrated with ``checkerboard.py``."""

    pattern: tuple[int, ...]
    var_names: tuple[str, ...]
    bounds: tuple[tuple[Q, Q], ...]
    method: str  # "schur_box" | "schur_wall" | "congruent_bernstein"
    status: str
    certified_inertia: tuple[int, int, int] | None
    wall_inertias: tuple[tuple[int, int, int], ...] | None
    domain_valid: bool
    certified_subboxes: int
    unresolved_subboxes: int
    max_depth_reached: int
    root_minor_extrema: tuple[tuple[Q, Q], ...]
    witnesses: tuple[PointWitness, ...]


def _verify_witness_against_checkerboard(slab_box: SlabBox, pattern: tuple[int, ...], w: PointWitness) -> None:
    """Defense-in-depth cross-check of any returned witness directly against ``checkerboard.evaluate``."""
    slab_pt = slab_box.slab_at(w.point)
    case: Case = evaluate(slab_pt, pattern)
    require_cert(
        case.modes.inertia == w.inertia,
        "CHECKERBOARD_MISMATCH",
        f"witness inertia {w.inertia} disagrees with checkerboard.evaluate {case.modes.inertia}",
    )
    if w.inertia[2] > 0:
        require_cert(w.mode_vector is not None, "WITNESS_MISSING", "missing negative mode vector")
        e_val = quadratic_form(case.tangent, w.mode_vector)
        require_cert(e_val < 0, "WITNESS_NONNEG", f"v^T K v = {e_val} is not strictly negative")
    elif w.inertia[1] > 0:
        require_cert(w.mode_vector is not None, "WITNESS_MISSING", "missing neutral mode vector")
        for row in case.tangent:
            dot_val = sum(a * b for a, b in zip(row, w.mode_vector))
            require_cert(dot_val == 0, "WITNESS_NONNULL", "neutral witness is not in kernel(K)")


def certify_slab_box(
    slab_box: SlabBox,
    pattern: tuple[int, ...],
    *,
    wall: Q | int | None = None,
    block_size: int = 1,
    max_depth: int = 14,
    max_boxes: int = 512,
    stop_on_bifurcation: bool = True,
) -> SlabBoxCertificate:
    """Certify mode inertia and domain validity over a continuous ``SlabBox``.

    Uses exact cleared-denominator leading principal minors + multivariate Bernstein
    convex hulls (``schur_box``), with optional exact synthetic wall division.
    """
    model = build_cleared_slab_model(slab_box, pattern)
    bounds_pairs = tuple((iv.lo, iv.hi) for iv in slab_box.bounds)

    # 1. Certify strictly positive denominator and positive arch thrust / tie tension on box.
    for poly_check in (model.tangent_den, model.thrust_den, model.tension_den):
        st, pt, _ = _certify_positive_polynomial(
            poly_check, slab_box.bounds, max_depth=max_depth, max_boxes=max_boxes
        )
        require_cert(st == "VALID", "DENOM_NOT_POSITIVE", f"cleared denominator check failed: {st} at {pt}")

    for poly_dom in model.thrust_nums + model.tension_nums:
        st, pt, _ = _certify_positive_polynomial(
            poly_dom, slab_box.bounds, max_depth=max_depth, max_boxes=max_boxes
        )
        if st == "VIOLATION":
            return SlabBoxCertificate(
                pattern=model.pattern,
                var_names=slab_box.var_names,
                bounds=bounds_pairs,
                method="schur_box",
                status="DOMAIN_VIOLATION",
                certified_inertia=None,
                wall_inertias=None,
                domain_valid=False,
                certified_subboxes=0,
                unresolved_subboxes=1,
                max_depth_reached=0,
                root_minor_extrema=(),
                witnesses=(PointWitness(pt or (), (0, 0, 0), None, None),),
            )
        if st != "VALID":
            return SlabBoxCertificate(
                pattern=model.pattern,
                var_names=slab_box.var_names,
                bounds=bounds_pairs,
                method="schur_box",
                status="UNRESOLVED_DOMAIN",
                certified_inertia=None,
                wall_inertias=None,
                domain_valid=False,
                certified_subboxes=0,
                unresolved_subboxes=1,
                max_depth_reached=max_depth,
                root_minor_extrema=(),
                witnesses=(),
            )

    # 2. Exact rational wall crossing mode (single-shot synthetic division).
    if wall is not None:
        res = schur_box_certify(model.tangent_num, bounds_pairs, wall=wall, block_size=block_size)
        wall_pt = (exact_q(wall),) + tuple(iv.mid() for iv in slab_box.bounds[1:])
        wall_w = _make_witness(model.tangent_num, wall_pt)
        require_cert(wall_w.inertia == res.inertias[1], "WALL_WITNESS_MISMATCH", "wall witness inertia mismatch")
        _verify_witness_against_checkerboard(slab_box, model.pattern, wall_w)
        return SlabBoxCertificate(
            pattern=model.pattern,
            var_names=slab_box.var_names,
            bounds=bounds_pairs,
            method="schur_wall",
            status="CERTIFIED_WALL_CROSSING",
            certified_inertia=None,
            wall_inertias=res.inertias,
            domain_valid=True,
            certified_subboxes=1,
            unresolved_subboxes=0,
            max_depth_reached=0,
            root_minor_extrema=res.extrema,
            witnesses=(wall_w,),
        )

    # 3. Adaptive exact Schur-box certification.
    adapt = certify_poly_box_adaptive(
        model.tangent_num,
        bounds_pairs,
        max_depth=max_depth,
        max_boxes=max_boxes,
        stop_on_bifurcation=stop_on_bifurcation,
    )
    for w in adapt.witnesses:
        _verify_witness_against_checkerboard(slab_box, model.pattern, w)

    return SlabBoxCertificate(
        pattern=model.pattern,
        var_names=slab_box.var_names,
        bounds=bounds_pairs,
        method="schur_box",
        status=adapt.status,
        certified_inertia=adapt.certified_inertia,
        wall_inertias=None,
        domain_valid=True,
        certified_subboxes=adapt.certified_subboxes,
        unresolved_subboxes=adapt.unresolved_subboxes,
        max_depth_reached=adapt.max_depth_reached,
        root_minor_extrema=adapt.root_minor_extrema,
        witnesses=adapt.witnesses,
    )


def certify_slab_box_congruent(
    slab_box: SlabBox,
    pattern: tuple[int, ...],
    *,
    max_depth: int = 12,
    max_boxes: int = 512,
    stop_on_bifurcation: bool = True,
) -> SlabBoxCertificate:
    """Exact congruence-preconditioned Bernstein-Gershgorin certifier (Theorem B2).

    Avoids polynomial determinants completely: at each subbox midpoint ``theta_c``,
    computes exact rational diagonal congruence ``C K(theta_c) C^T = D`` and bounds
    ``E(theta) = C (P(theta) - Delta(theta) K(theta_c)) C^T / Delta(theta)`` via
    multivariate Bernstein hulls. Certifies high-dimensional simultaneous tolerance
    boxes (4D-6D) and handles indefinite matrices with zero leading pivots.
    """
    model = build_cleared_slab_model(slab_box, pattern)
    bounds_pairs = tuple((iv.lo, iv.hi) for iv in slab_box.bounds)
    n = model.tangent_num.dim
    m = len(slab_box.var_names)
    d_max = exact_int(max_depth, min_value=0, max_value=30)
    b_max = exact_int(max_boxes, min_value=1, max_value=16384)

    # 1. Domain validity check.
    for poly_dom in (model.tangent_den, model.thrust_den, model.tension_den):
        st, _, _ = _certify_positive_polynomial(poly_dom, slab_box.bounds, max_depth=d_max, max_boxes=b_max)
        require_cert(st == "VALID", "DENOM_NOT_POSITIVE", "cleared denominator not certified positive")
    for poly_dom in model.thrust_nums + model.tension_nums:
        st, pt, _ = _certify_positive_polynomial(poly_dom, slab_box.bounds, max_depth=d_max, max_boxes=b_max)
        if st != "VALID":
            return SlabBoxCertificate(
                pattern=model.pattern,
                var_names=slab_box.var_names,
                bounds=bounds_pairs,
                method="congruent_bernstein",
                status="DOMAIN_VIOLATION" if st == "VIOLATION" else "UNRESOLVED_DOMAIN",
                certified_inertia=None,
                wall_inertias=None,
                domain_valid=False,
                certified_subboxes=0,
                unresolved_subboxes=1,
                max_depth_reached=0,
                root_minor_extrema=(),
                witnesses=(PointWitness(pt, (0, 0, 0), None, None),) if pt else (),
            )

    def _try_certify_subbox(box: tuple[QInterval, ...]) -> tuple[bool, PointWitness]:
        mid_pt = tuple(iv.mid() for iv in box)
        den_c = model.tangent_den.eval_point(mid_pt)
        require_cert(den_c > 0, "CONG_DEN_SIGN", "midpoint denominator must be positive")
        k_c = tuple(
            tuple(entry.eval_point(mid_pt) / den_c for entry in row)
            for row in model.tangent_num.entries
        )
        c_mat, pivots, modes = exact_congruence(k_c)
        vec = modes.witness
        energy = quadratic_form(k_c, vec) if vec is not None else None
        witness = PointWitness(mid_pt, modes.inertia, vec, energy)
        if modes.inertia[1] > 0:
            return False, witness

        den_iv = bernstein_enclosure(model.tangent_den, box)
        if den_iv.lo <= 0:
            return False, witness

        # Form centered polynomial numerator dP(theta) = P(theta) - Delta(theta) * K_c.
        dp_mat = [
            [
                model.tangent_num.entries[i][j] - model.tangent_den * k_c[i][j]
                for j in range(n)
            ]
            for i in range(n)
        ]
        # Compute E_num = C * dP * C^T directly as polynomials (zero wrapping error).
        t_mat: list[list[Poly]] = [[Poly(m) for _ in range(n)] for _ in range(n)]
        for i in range(n):
            for k in range(n):
                cik = c_mat[i][k]
                if cik == 0:
                    continue
                for j in range(n):
                    if dp_mat[k][j].terms:
                        t_mat[i][j] = t_mat[i][j] + dp_mat[k][j] * cik

        row_radii = [Q(0)] * n
        for i in range(n):
            for j in range(i, n):
                e_poly = Poly(m)
                for k in range(n):
                    cjk = c_mat[j][k]
                    if cjk != 0 and t_mat[i][k].terms:
                        e_poly = e_poly + t_mat[i][k] * cjk
                num_iv = bernstein_enclosure(e_poly, box)
                rad = num_iv.abs_max() / den_iv.lo
                row_radii[i] += rad
                if i != j:
                    row_radii[j] += rad

        certified = all(abs(pivots[i]) > row_radii[i] for i in range(n))
        return certified, witness

    stack: list[tuple[tuple[QInterval, ...], int]] = [(slab_box.bounds, 0)]
    observed: dict[tuple[int, int, int], PointWitness] = {}
    certified_inertias: set[tuple[int, int, int]] = set()
    certified_count = 0
    unresolved_count = 0
    max_depth_seen = 0
    processed = 0

    while stack:
        box, depth = stack.pop()
        if depth > max_depth_seen:
            max_depth_seen = depth
        processed += 1

        ok, witness = _try_certify_subbox(box)
        if witness.inertia not in observed:
            observed[witness.inertia] = witness
        if ok:
            certified_inertias.add(witness.inertia)
            certified_count += 1
        if stop_on_bifurcation and (len(observed) > 1 or witness.inertia[1] > 0):
            ordered = tuple(observed[k] for k in sorted(observed))
            for w in ordered:
                _verify_witness_against_checkerboard(slab_box, model.pattern, w)
            return SlabBoxCertificate(
                pattern=model.pattern,
                var_names=slab_box.var_names,
                bounds=bounds_pairs,
                method="congruent_bernstein",
                status="BIFURCATION_WITNESS",
                certified_inertia=None,
                wall_inertias=None,
                domain_valid=True,
                certified_subboxes=certified_count,
                unresolved_subboxes=len(stack) + unresolved_count + (0 if ok else 1),
                max_depth_reached=max_depth_seen,
                root_minor_extrema=(),
                witnesses=ordered,
            )
        if ok:
            continue

        if depth >= d_max or processed + len(stack) >= b_max:
            unresolved_count += 1
            continue

        axis = depth % m
        mid = box[axis].mid()
        left = tuple(QInterval(iv.lo, mid) if i == axis else iv for i, iv in enumerate(box))
        right = tuple(QInterval(mid, iv.hi) if i == axis else iv for i, iv in enumerate(box))
        stack.append((right, depth + 1))
        stack.append((left, depth + 1))

    ordered_w = tuple(observed[k] for k in sorted(observed))
    for w in ordered_w:
        _verify_witness_against_checkerboard(slab_box, model.pattern, w)

    if len(observed) > 1 or any(k[1] > 0 for k in observed):
        status = "BIFURCATION_WITNESS"
        cert_in = None
    elif unresolved_count == 0 and len(certified_inertias) == 1:
        cert_in = next(iter(certified_inertias))
        status = (
            "CERTIFIED_POSITIVE_DEFINITE"
            if cert_in[0] == n
            else "CERTIFIED_CONSTANT_INDEFINITE"
        )
    else:
        status = "UNRESOLVED"
        cert_in = None

    return SlabBoxCertificate(
        pattern=model.pattern,
        var_names=slab_box.var_names,
        bounds=bounds_pairs,
        method="congruent_bernstein",
        status=status,
        certified_inertia=cert_in,
        wall_inertias=None,
        domain_valid=True,
        certified_subboxes=certified_count,
        unresolved_subboxes=unresolved_count,
        max_depth_reached=max_depth_seen,
        root_minor_extrema=(),
        witnesses=ordered_w,
    )


def certify_all_checkerboard_patterns(
    slab_box: SlabBox,
    *,
    method: str = "schur_box",
    max_depth: int = 14,
    max_boxes: int = 512,
) -> tuple[SlabBoxCertificate, ...]:
    """Certify all 7 checkerboard patterns matching ``checkerboard.certify``."""
    require_cert(method in ("schur_box", "congruent_bernstein"), "BAD_METHOD", f"unknown method {method!r}")
    fn = certify_slab_box if method == "schur_box" else certify_slab_box_congruent
    return tuple(
        fn(slab_box, pat, max_depth=max_depth, max_boxes=max_boxes)
        for pat in CHECKERBOARD_PATTERNS
    )
