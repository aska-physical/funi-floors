"""Outward rational enclosures of the prestressed compatible-tie model."""

from fractions import Fraction as Q
from math import isqrt

SCALE = 10**9


def _down(x: Q) -> Q:
    return Q((x * SCALE) // 1, SCALE)


def _up(x: Q) -> Q:
    return -_down(-x)


def _exp_bounds() -> tuple[Q, Q]:
    """Enclose exp(2 × (175 - 50)/58) by positive terms and a geometric tail."""
    x = Q(125, 29)
    lo = hi = term_lo = term_hi = Q(1)
    for n in range(1, 25):
        term_lo = _down(term_lo * x / n)
        term_hi = _up(term_hi * x / n)
        lo += term_lo
        hi += term_hi
    return lo, hi + _up(term_hi * x / 25 / (1 - x / 26))


def tied() -> dict[str, Q | int]:
    """Bracket both quarter sections and the full-load factored rib reaction."""
    width, span, rise, ribs = 3, 9, Q(285, 1000), 4
    concrete = Q(55, 1000) + Q(ribs * 65 * 220, width * 10**6)
    ties = Q(ribs * (360 * 1600 + 980 * 7800), width * 10**6)
    mass = 2400 * concrete + Q(64, 10) + ties
    g, q = 1 + mass * Q(980665, 10**8), Q(15)
    out = {"tied_mass_kg_m2": mass, "tied_g_kPa": g}

    def record(name: str, lower: Q, upper: Q) -> tuple[Q, Q]:
        if lower > upper:
            raise ValueError("inverted interval")
        lo, hi = _down(lower), _up(upper)
        out[f"tied_{name}_lo"] = lo
        out[f"tied_{name}_hi"] = hi
        return lo, hi

    def gate(name: str, lo: Q, hi: Q, limit: Q | int) -> None:
        if max(abs(lo), abs(hi)) <= limit:
            out[f"tied_{name}_ok"] = 1
        elif lo > limit or hi < -limit:
            out[f"tied_{name}_ok"] = 0
        else:
            raise ValueError("unresolved limit")

    exp_lo, exp_hi = record("exp", *_exp_bounds())
    root = isqrt(50 * SCALE**2)
    sqrt_lo, sqrt_hi = record("sqrt50", Q(root, SCALE), Q(root + 1, SCALE))
    inertia = Q(ribs * 65 * 115**3 + width * 1000 * 55**3, 12)
    ea = ribs * (360 * 195800 + 980 * 165000)
    coefficient = 15 * 4700 * inertia / (8 * 285**2 * ea)
    chi = record("chi", coefficient * sqrt_lo, coefficient * sqrt_hi)

    def prestress(exponential: Q) -> Q:
        return Q(ribs * 980 * 435, 1000) * (exponential - 1) / (exponential + 1)

    force = record("P_kN", prestress(exp_lo), prestress(exp_hi))

    def compatible(name: str, pressure: Q) -> tuple[Q, Q]:
        rigid = pressure * width * span**2 / (8 * rise)
        # For each fixed p the slope in c has the sign of p - rigid.
        corners = [(rigid + c * p) / (1 + c) for c in chi for p in force]
        return record(name, min(corners), max(corners))

    low, high = compatible("half_H_kN", g + q / 2)
    z = 3 * rise / 4
    beam_left = width * span**2 * (3 * g / 32 + q / 16)
    beam_right = width * span**2 * (3 * g / 32 + q / 32)
    sides = (("left", beam_left), ("right", beam_right))
    for side, beam in sides:
        record(side + "_M_kNm", beam - z * high, beam - z * low)
    offsets = {}
    for side, beam in sides:
        offsets[side] = record(side + "_e_mm", 1000 * (beam / high - z), 1000 * (beam / low - z))
    full = compatible("full_uls_H_kN", (6 * g + 8 * q) / 5)
    per_rib = record("full_uls_rib_kN", full[0] / ribs, full[1] / ribs)
    for side, bounds in offsets.items():
        gate(side + "_kern", *bounds, Q(115, 6))
    gate("graded_tear", *per_rib, 720)
    return out
