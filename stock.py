"""Exact 6 m and 12 m cutting stock for a single material and diameter.

Lengths and kerf are integer mm. Prices are cents per stock bar. For each
remaining multiset, place its longest piece on the next bar and try every
feasible combination of companions. Any feasible packing can put that bar
first, so this enumerates the Kantorovich assignments up to bar permutation.
Minimize purchase cost, then purchased length, then number of bars.
"""

import ctypes as ct
from dataclasses import dataclass
from itertools import islice, product
from math import prod
from pathlib import Path
from typing import Iterable


@dataclass(frozen=True)
class Plan:
    cost: int
    bars: tuple[tuple[int, tuple[int, ...]], ...]  # (stock length, cuts)

    @property
    def counts(self) -> tuple[int, int]:
        short = sum(length == 6000 for length, _ in self.bars)
        return short, len(self.bars) - short


def _inputs(pieces, kerf, prices):
    order = tuple(islice(pieces, 129))
    prices = tuple(islice(prices, 3))
    if len(order) > 128 or any(type(x) is not int or not 1 <= x <= 12000 for x in order):
        raise ValueError("expected up to 128 cut lengths in 1..12000 mm")
    if type(kerf) is not int or not 0 <= kerf <= 12000:
        raise ValueError("kerf must be an integer in 0..12000 mm")
    if len(prices) != 2 or any(type(x) is not int or not 1 <= x <= 10**9 for x in prices):
        raise ValueError("expected two integer prices in 1..1000000000 cents")
    return order, prices


def optimize(pieces: Iterable[int], kerf: int, prices=(600, 1100)) -> Plan:
    """Solve up to 128 cuts and 8192 demand states, charging kerf between cuts."""
    order, prices = _inputs(pieces, kerf, prices)
    lengths = sorted(set(order), reverse=True)
    demand = tuple(order.count(x) for x in lengths)
    if prod(n + 1 for n in demand) > 8192:
        raise ValueError("order exceeds 8192 demand states")
    widths = [x + kerf for x in lengths]
    limits = [(12000 + kerf) // w for w in widths]
    # Mixed-radix order puts every possible remainder before its parent.
    # In a score tie, take more of the longest differing cut first.
    table = {}
    for state in product(*(range(n + 1) for n in demand)):
        if not any(state):
            table[state] = (0, 0, 0), ()
            continue
        first = next(i for i, n in enumerate(state) if n)
        choices = [range(min(n, limits[i]), 0 if i == first else -1, -1)
                   for i, n in enumerate(state)]
        best = None
        for take in product(*choices):
            used = sum(w * n for w, n in zip(widths, take)) - kerf
            if used > 12000:
                continue
            rest = tuple(r - n for r, n in zip(state, take))
            (cost, length, count), tail = table[rest]
            short = used <= 6000 and prices[0] <= prices[1]
            bar = 6000 if short else 12000
            score = cost + prices[0 if short else 1], length + bar, count + 1
            if best is None or score < best[0]:
                cuts = tuple(x for x, n in zip(lengths, take) for _ in range(n))
                best = score, ((bar, cuts),) + tail
        table[state] = best
    score, bars = table[demand]
    return Plan(score[0], bars)


class Native:
    """Use an explicitly supplied shared library built from stock.c."""

    def __init__(self, path: str | Path):
        solve = ct.CDLL(str(Path(path).resolve())).stock_optimize
        integer = ct.c_int32
        array = ct.POINTER(integer)
        solve.argtypes = [array, ct.c_size_t, integer, integer, integer, array, array]
        solve.restype = ct.c_int64
        self._solve = solve

    def optimize(self, pieces: Iterable[int], kerf: int, prices=(600, 1100)) -> Plan:
        order, prices = _inputs(pieces, kerf, prices)
        array = ct.c_int32 * len(order)
        starts, cuts = array(), array()
        cost = self._solve(array(*order), len(order), kerf, *prices, starts, cuts)
        if cost == -2:
            raise MemoryError("stock optimizer allocation failed")
        if cost < 0:
            raise ValueError("order exceeds native solver bounds")
        bars = []
        i = 0
        while i < len(order):
            j = i + 1
            while j < len(order) and not starts[j]:
                j += 1
            bars.append((starts[i], tuple(cuts[i:j])))
            i = j
        return Plan(cost, tuple(bars))
