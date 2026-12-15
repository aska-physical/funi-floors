"""Closed-box extrema for the vertical joints and two-mode rib in README.md."""

from dataclasses import dataclass
from fractions import Fraction as Q
from typing import NamedTuple

import modes


class Point(NamedTuple):
    span: Q
    rise: Q
    thickness: Q
    eta: Q
    spread: Q
    mu: Q
    capacity: Q


@dataclass(frozen=True)
class Box:
    low: Point
    high: Point

    def __post_init__(self):
        for name in ("low", "high"):
            p = getattr(self, name)
            if not isinstance(p, Point) or any(type(v) not in (int, Q) for v in p):
                raise ValueError("expected seven integers or Fractions")
            object.__setattr__(self, name, Point(*map(Q, p)))
        lo, hi = self.low, self.high
        if any(a > b for a, b in zip(lo, hi)):
            raise ValueError("reversed interval")
        if (min(lo.span, lo.thickness, lo.capacity) <= 0 or lo.rise <= 5
                or lo.spread < 0 or hi.spread > 20 or lo.mu < 0
                or lo.eta < 0 or hi.eta > Q(1, 8) or 2*hi.rise >= lo.span):
            raise ValueError("outside the rib model")

    def midpoint(self):
        return Point(*((a + b)/2 for a, b in zip(self.low, self.high)))


def seat(delta):
    return delta*(20 - delta)*Q(1, 20)


def heights(box):
    a, b = box.low.spread, box.high.spread
    return min(seat(a), seat(b)), seat(min(b, max(a, Q(10))))


def peak(f, b, eta):
    """Maximum |e| on both half-spans, including a support maximum."""
    a = eta*(f - b)
    if a <= 2*b:
        return b
    return Q(a*a, 4*(a - b))


class Extrema(NamedTuple):
    eccentricity: Q
    shear_ratio: Q
    edge_stress: Q
    thrust: Q
    load: Q


def envelope(box, spacing):
    """Each maximum is attained, sometimes at a different parameter tuple."""
    if type(spacing) is not int or spacing < 300:
        raise ValueError("expected whole millimetres at least a rib width apart")
    lo, hi = box.low, box.high
    b_min, b = heights(box)
    g = lo.rise - b
    t, eta, length = lo.thickness, hi.eta, hi.span
    h = Q(spacing, 125)*length**2/(8*g)
    stress = h/(300*t)*(1 + 6*peak(lo.rise, b, eta)/t)
    load = Q(3, 64)*Q(spacing, 125)*length**4/(10000*300*t*g**3)
    return Extrema(peak(hi.rise, b, eta), (4 + 2*eta)*(hi.rise - b_min)/lo.span,
                   stress, h, load)


def static_mask(low, maxima):
    return (int(6*maxima.eccentricity > low.thickness)
            | 2*int(maxima.shear_ratio > low.mu)
            | 4*int(maxima.edge_stress > low.capacity))


def failure_mask(box, maxima):
    """The first loss decreases with imperfection. Both maxima are simultaneous."""
    lost = modes.lost(maxima.load, box.high.eta/125000)
    return static_mask(box.low, maxima) | 8*int(lost)


def catalogue_box(t, f):
    return Box(Point(8980, f - 5, t - 2, Q(3, 40), 2, Q(17, 100), 15),
               Point(9020, f + 5, t + 2, Q(1, 8), 14, Q(23, 100), 21))
