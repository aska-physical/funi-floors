"""Exact purchasing decisions for a 3 m cassette and one square interior support.

The catalog prices and blank allowances are illustrative. Only the innermost
stirrup ring is priced. Outer critical sections, anchorage, detailing and
construction approval remain outside this purchasing model.
"""

from dataclasses import dataclass, replace
from fractions import Fraction
from math import ceil

import stock


@dataclass(frozen=True)
class Spec:
    """Shop dimensions in whole mm and live pressure in Pa."""

    span: int
    shell: int
    spacing: int
    kerf: int
    live: int = 15000

    def __post_init__(self):
        if any(type(x) is not int for x in vars(self).values()):
            raise ValueError("shop dimensions and pressure must be integers")
        if not (2000 <= self.span <= 12000 and 30 <= self.shell <= 120):
            raise ValueError("span or shell outside catalog")
        if not (50 <= self.spacing <= (280 + self.shell) // 2):
            raise ValueError("stirrup pitch must be in [50, d/2] mm")
        if not (0 <= self.kerf <= 20 and 0 <= self.live <= 30000):
            raise ValueError("kerf or live pressure outside catalog")


@dataclass(frozen=True)
class Tolerance:
    """Independent, inclusive plus/minus radii in whole mm."""

    span: int = 0
    shell: int = 0
    spacing: int = 0
    kerf: int = 0

    def __post_init__(self):
        if any(type(x) is not int or x < 0 for x in vars(self).values()):
            raise ValueError("tolerances must be nonnegative integers")


@dataclass(frozen=True)
class BOM:
    """Each stock pair counts 6 m and 12 m bars respectively. Cost is in cents."""

    tie_mm: int
    ties: int
    rails: int
    tie_stock: tuple[int, int]
    rail_stock: tuple[int, int]
    cost: int


@dataclass(frozen=True)
class Decision:
    status: str
    bom: BOM | None
    witness: tuple[Spec, Spec] | None


def demand(spec: Spec) -> tuple[Fraction, Fraction]:
    """Return rigid funicular thrust (N) and patterned peak shear (MPa)."""
    if type(spec) is not Spec:
        raise ValueError("expected Spec")
    length = spec.span
    dead = 1910 + 24 * (spec.shell - 55)  # Pa, 24 kN/m³ shell increment
    qu = Fraction(6 * (dead + 1000) + 8 * spec.live, 5_000_000)  # N/mm²
    thrust = qu * 3000 * length**2 / (8 * 285)

    # Square-column specialization of verify.evaluate_punching_shear_collar
    # and its ACI 318-14 §8.10.7.2 patterned moment on the clear span, in N mm.
    d = 280 + spec.shell
    b = 500 + d
    vu = qu * (length**2 - b**2)
    moment = Fraction(56 * spec.live * length * (length - 500)**2, 1_000_000_000)
    jc = Fraction(d * b * (4 * b**2 + d**2), 6)
    peak = vu / (4 * b * d) + Fraction(2, 5) * moment * b / (2 * jc)
    return thrust, peak


def _rail_count(d: int, spacing: int, peak: Fraction) -> int:
    """ACI 318M-19 §§22.6.5–7, C50, normal weight, no collar credit."""
    nominal = peak / Fraction(3, 4)
    if nominal**2 > Fraction(50, 4):
        raise ValueError("stirrup punching stress cap exceeded")
    # λs² f'c with d > 250. The square interior column and depth bounds
    # make 0.33 the governing coefficient in Table 22.6.5.2.
    scaled_fc = Fraction(500 * 50, 250 + d)
    if nominal**2 <= Fraction(33, 100)**2 * scaled_fc:
        return 0
    # One D10 U-stirrup per rail, equal numbers on all four sides.
    per_rail = Fraction(2 * 78 * 400, 4 * (500 + d) * spacing)
    vc_squared = Fraction(17, 100)**2 * scaled_fc
    rails = 4
    while True:
        residual = nominal - rails * per_rail
        if residual <= 0 or residual**2 <= vc_squared:
            return rails
        rails += 4


def order(spec: Spec, optimize=stock.optimize) -> BOM:
    """Price each steel SKU separately using the given exact stock solver."""
    thrust, peak = demand(spec)
    # Smallest catalog diameter fitting twelve sockets at 400 MPa design stress.
    for diameter, area in ((22, 380), (25, 490), (32, 804)):
        ties = ceil(thrust / (400 * area))
        if ties <= 12:
            break
    else:
        raise ValueError("tie demand exceeds catalog")
    d = 280 + spec.shell
    rails = _rail_count(d, spec.spacing, peak)
    tie_plan = optimize((spec.span,) * ties, spec.kerf, (6 * area, 11 * area))
    rail_plan = optimize((2 * d + 330,) * rails, spec.kerf, (600, 1100))
    return BOM(diameter, ties, rails, tie_plan.counts, rail_plan.counts,
               tie_plan.cost + rail_plan.cost)


def _adjacent(low: Spec, high: Spec, baseline: BOM, optimize) -> tuple[Spec, Spec]:
    """Bisect a grid path whose endpoints have different purchase orders."""
    for axis in ("span", "shell", "spacing", "kerf"):
        end = getattr(high, axis)
        start = getattr(low, axis)
        if end == start:
            continue
        target = replace(low, **{axis: end})
        if order(target, optimize) == baseline:
            low = target
            continue
        while end - start > 1:
            mid = (start + end) // 2
            if order(replace(low, **{axis: mid}), optimize) == baseline:
                start = mid
            else:
                end = mid
        return replace(low, **{axis: start}), replace(low, **{axis: end})
    raise ValueError("inconsistent stock solver")


def detect(spec: Spec, tolerance: Tolerance, optimize=stock.optimize) -> Decision:
    """Certify the closed box or exhibit adjacent whole-mm orders.

    Tie SKU increases lexicographically with span and shell. Rail count
    increases with span and pitch but decreases with shell (see MECHANICS.md
    for the bound including self-weight). Once SKUs agree, longer cuts or
    wider kerf can only remove feasible packings. Hence four corners suffice.
    Invalid geometry or capacity anywhere in the box raises ValueError.
    """
    if type(spec) is not Spec or type(tolerance) is not Tolerance:
        raise ValueError("expected Spec and Tolerance")
    low = replace(spec, **{k: getattr(spec, k) - v for k, v in vars(tolerance).items()})
    high = replace(spec, **{k: getattr(spec, k) + v for k, v in vars(tolerance).items()})
    # Check all extrema before returning even an ambiguous decision.
    corners = low, high, replace(low, shell=high.shell), replace(high, shell=low.shell)
    purchases = {point: order(point, optimize) for point in dict.fromkeys(corners)}
    baseline = purchases[low]
    for point, bom in purchases.items():
        if bom != baseline:
            pair = _adjacent(low, point, baseline, optimize)
            return Decision("HOLD_AMBIGUOUS", None, pair)
    return Decision("CERTIFIED_INVARIANT", baseline, None)
