"""Exact initial-stress check for equal shallow bays with shared spring supports.

Units are metres and kN. See MECHANICS.md for the energy, restraints and limits.
"""
from __future__ import annotations

from dataclasses import dataclass, fields
from fractions import Fraction as Q


Vector = tuple[Q, ...]
Matrix = tuple[Vector, ...]


def _exact(value: int | Q) -> Q:
    if type(value) not in (int, Q):
        raise ValueError("use integers or fractions")
    return Q(value)


@dataclass(frozen=True)
class Slab:
    span: Q = 9
    rise: Q = Q(285, 1000)
    shell: Q = Q(55, 1000)
    dead: Q = 9           # kN/m including superimposed dead load
    live: Q = 45          # kN/m when loaded
    bending: Q = 2450     # EI, kN m²
    axial: Q = 6_000_000  # EA of the arch, kN
    tie: Q = 930_000      # EA of each bay tie, kN
    column: Q = 30_000    # horizontal stiffness per interior column, kN/m
    prestress: Q = 1660   # initial tie tension, kN

    def __post_init__(self):
        for field in fields(self):
            value = _exact(getattr(self, field.name))
            if value < 0 or (not value and field.name not in ("live", "column")):
                raise ValueError(f"invalid {field.name}")
            object.__setattr__(self, field.name, value)
        if self.rise * 2 >= self.span:
            raise ValueError("rise outside shallow arch model")


@dataclass(frozen=True)
class Modes:
    inertia: tuple[int, int, int]  # positive, zero, negative
    witness: Vector | None        # negative direction preferred to a null mode


def inertia(matrix: Matrix) -> Modes:
    """Symmetric elimination by congruence, retaining the original coordinates."""
    a = [[_exact(x) for x in row] for row in matrix]
    n = len(a)
    if not n or any(len(row) != n for row in a) or a != list(map(list, zip(*a))):
        raise ValueError("expected a nonempty symmetric square matrix")
    basis = [[Q(i == j) for i in range(n)] for j in range(n)]
    pos = neg = 0
    negative = neutral = None
    for k in range(n):
        if not a[k][k]:
            # An isotropic vector need not be in the kernel. Add ±e_j
            # so that the cross term and the j diagonal cannot cancel.
            j = next((j for j in range(k + 1, n) if a[k][j]), None)
            if j is None:
                neutral = tuple(basis[k])
                continue
            sign = 1 if a[k][j] * a[j][j] >= 0 else -1
            a[k][k] = 2 * sign * a[k][j] + a[j][j]
            for i in range(k + 1, n):
                a[k][i] = a[i][k] = a[k][i] + sign * a[j][i]
            basis[k] = [x + sign * y for x, y in zip(basis[k], basis[j])]
        pivot = a[k][k]
        if pivot < 0:
            neg += 1
            negative = negative or tuple(basis[k])
        else:
            pos += 1
        for i in range(k + 1, n):
            if a[k][i]:
                scale = a[k][i] / pivot
                basis[i] = [x - scale * y for x, y in zip(basis[i], basis[k])]
                for j in range(i, n):
                    a[i][j] = a[j][i] = a[i][j] - scale * a[k][j]
    return Modes((pos, n - pos - neg, neg), negative or neutral)


def _spreads(force: Vector, spring: Q, column: Q) -> Vector:
    """Solve (spring BᵀB + column I)x = Bᵀ force and return Bx.

    The two end abutments are fixed. B takes successive differences.
    """
    upper, rhs = [], []
    for left, right in zip(force, force[1:]):
        pivot = 2 * spring + column - (spring * upper[-1] if upper else 0)
        upper.append(spring / pivot)
        rhs.append((left - right + (spring * rhs[-1] if rhs else 0)) / pivot)
    x = [Q(0)] * (len(force) + 1)
    for i in reversed(range(len(rhs))):
        x[i + 1] = rhs[i] + upper[i] * x[i + 2]
    return tuple(right - left for left, right in zip(x, x[1:]))


@dataclass(frozen=True)
class Escape:
    bay: int                  # zero based
    station: Q                # x / span
    moment: Q                 # signed kN m
    eccentricity: Q           # signed m


@dataclass(frozen=True)
class Case:
    pattern: tuple[int, ...]
    spread: Vector
    thrust: Vector
    tension: Vector
    tangent: Matrix
    modes: Modes
    escapes: tuple[Escape, ...]

    @property
    def safe(self) -> bool:
        return not self.escapes and self.modes.inertia[0] == len(self.pattern)


@dataclass(frozen=True)
class Report:
    single: Case
    alternating: tuple[Case, ...]

    @property
    def failed_spans(self) -> tuple[int, ...]:
        return tuple(sorted({len(c.pattern) for c in self.alternating if not c.safe}))

    @property
    def safe(self) -> bool:
        return self.single.safe and not self.failed_spans


def evaluate(slab: Slab, pattern: tuple[int, ...]) -> Case:
    """Return the full rational certificate for one whole-bay loading."""
    if type(pattern) is not tuple or not 1 <= len(pattern) <= 4 or any(
        type(bit) is not int or bit not in (0, 1) for bit in pattern
    ):
        raise ValueError("expected one to four binary load flags")
    L, f = slab.span, slab.rise
    ka, kt = slab.axial / L, slab.tie / L
    # Force method, including arch shortening and tie extension.
    kh = 15 * slab.bending / (8 * f**2 * L)
    rigid = tuple((slab.dead + bit * slab.live) * L**2 / (8 * f) for bit in pattern)
    fixed = tuple(h / (1 + kh / ka) for h in rigid)
    spring = kh / (1 + kh / ka)
    spread = _spreads(fixed, kt + spring, slab.column)
    thrust = tuple(h - spring * d for h, d in zip(fixed, spread))
    tension = tuple(slab.prestress + kt * d for d in spread)
    if min(tension) <= 0 or min(thrust) <= 0:
        raise ValueError("slack tie or loss of arch compression outside model")

    escapes = []
    for i, (h0, h) in enumerate(zip(rigid, thrust)):
        # The exact extrema occur at the crown for a whole-bay UDL.
        for station in (Q(1, 4), Q(1, 2), Q(3, 4)):
            moment = 4 * station * (1 - station) * f * (h0 - h)
            if 6 * abs(moment) > slab.shell * h:
                escapes.append(Escape(i, station, moment, moment / h))

    # Unit crown displacement in the simply supported UDL shape.
    # Condense the strictly positive support block by solving one RHS per bay.
    a = 128 * f / (25 * L)
    kb = 6144 * slab.bending / (125 * L**3)
    g = 4352 / (875 * L)
    rows = []
    for i, h in enumerate(thrust):
        force = tuple(ka * a if j == i else Q(0) for j in range(len(pattern)))
        response = _spreads(force, ka + kt, slab.column)
        diagonal = kb + ka * a**2 - g * h
        rows.append(tuple((diagonal if i == j else 0) - ka * a * d
                          for j, d in enumerate(response)))
    tangent = tuple(rows)
    return Case(pattern, spread, thrust, tension, tangent, inertia(tangent), tuple(escapes))


def certify(slab: Slab) -> Report:
    """Check the isolated full bay and both checkerboard phases of each span count."""
    return Report(evaluate(slab, (1,)), tuple(
        evaluate(slab, tuple((i + phase) % 2 for i in range(n)))
        for n in (2, 3, 4) for phase in (1, 0)
    ))
