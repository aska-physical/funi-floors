"""Exact conditional web and carbon connection checks in kN, mm and MPa."""

from fractions import Fraction as Q
from math import isqrt


def pin_forces(weights: tuple[int, ...], load: Q | int) -> tuple[Q, ...]:
    """Solve the equal-adherend shear-lag equations by shooting from the first pin."""
    if type(load) not in (Q, int) or load <= 0:
        raise ValueError("expected positive rational load")
    if (type(weights) is not tuple or not weights
            or any(type(w) is not int or w <= 0 for w in weights)):
        raise ValueError("expected positive integer interval weights")
    length = sum(weights)
    coupling = [Q(4 * w, length) for w in weights]

    def profile(first: Q) -> list[Q]:
        cumulative = [Q(0), first]
        for stiffness in coupling:
            last = cumulative[-1]
            increment = last - cumulative[-2] + stiffness * (2 * last - load)
            cumulative.append(last + increment)
        return cumulative

    # The terminal resultant is affine in the first pin force.
    intercept = profile(Q(0))[-1]
    slope = profile(Q(1))[-1] - intercept
    if slope <= 0:
        raise ValueError("singular interlock")
    t = profile((load - intercept) / slope)
    pins = tuple(b - a for a, b in zip(t, t[1:]))
    if min(pins) <= 0 or sum(pins) != load:
        raise ValueError("pin force imbalance")
    for i, lam in enumerate(coupling, 1):
        if (2 + 2 * lam) * t[i] - t[i - 1] - t[i + 1] != lam * load:
            raise ValueError("incompatible slip")
    return pins


def connections() -> dict[str, Q | int]:
    """Return one ordered certificate block. Gate values are 1 for pass and 0 for fail."""
    g, q = Q(291, 100), Q(15)
    span, width, rise, ribs = 9, 3, Q(285, 1000), 4
    rib_width, local_depth, shell = 65, 115, 55
    dead, live = Q(6, 5) * g * width, Q(8, 5) * q * width
    full = (dead + live) * span / 4
    antisym = live * span / 8
    half = full - antisym

    # sqrt(50) = 5 sqrt(2), so both terms have an exact common radical.
    phi = Q(3, 4)
    ligament = 48
    concrete = phi * ribs * 2 * rib_width * ligament * Q(17, 100) * 5 / 1000
    per_area = phi * 195800 * Q(4, 1000) / 1000
    diagonal_area = 65
    leg_cap = per_area * diagonal_area
    leg_sq = 2 * (full / (2 * ribs)) ** 2
    braced_sq = 2 * (concrete + ribs * leg_cap) ** 2

    def minimum_area(credit: Q) -> int:
        for area in range(diagonal_area + 1):
            if full**2 <= 2 * (credit + ribs * per_area * area) ** 2:
                return area
        raise ValueError("installed diagonal area insufficient")

    depth = 200 + 2 * ligament
    out = {
        "web_full_kN": full,
        "web_antisym_kN": antisym,
        "web_half_kN": half,
        "web_leg_kN2": leg_sq,
        "web_leg_cap_kN": leg_cap,
        "web_concrete_kN2": 2 * concrete**2,
        "web_braced_kN2": braced_sq,
        "web_concrete_ok": int(full**2 <= 2 * concrete**2),
        "web_legs_only_ok": int(leg_sq <= leg_cap**2),
        "web_braced_ok": int(full**2 <= braced_sq),
        "web_min_area_mm2": minimum_area(concrete),
        "web_min_area_legs_only_mm2": minimum_area(Q(0)),
        "web_required_depth_mm": depth,
        "web_local_fit": int(depth <= local_depth - shell),
        "web_corner_fit": int(depth <= 380 - shell),
    }

    def bounds(name, squared):
        ticks = isqrt((squared*10**6) // 1)
        lo, hi = Q(ticks, 1000), Q(ticks+1, 1000)
        if not lo**2 < squared < hi**2:
            raise ValueError("unresolved force bracket")
        out[name + "_lo"] = lo
        out[name + "_hi"] = hi

    bounds("web_leg_kN", leg_sq)
    bounds("web_concrete_kN", out["web_concrete_kN2"])
    bounds("web_braced_kN", braced_sq)

    nominal, reported = Q(700), Q(285682, 100) / ribs
    rigid = (dead + live) * span**2 / (8 * rise * ribs)
    sleeve, hole = 400, 40
    # Hypothetical pocket interface in series with the sleeve.
    pocket_area = 2 * local_depth * sleeve
    pocket_cap = Q(8 * pocket_area, 1000)
    projected = hole * rib_width
    shear_cap, pull_cap, bearing_cap = 260, 260, 100
    single_sq = rigid**2 / 2
    bearing_sq = single_sq * Q(1000, projected) ** 2
    out.update({
        "end_nominal_kN": nominal,
        "end_reported_kN": reported,
        "end_rigid_kN": rigid,
        "end_dowel_shortfall_kN": nominal - 480,
        "end_pocket_cap_kN": pocket_cap,
        "end_pocket_required_MPa": 1000 * rigid / pocket_area,
        "end_single_shear_kN2": single_sq,
        "end_single_pull_kN2": single_sq,
        "end_single_bearing_MPa2": bearing_sq,
        "end_single_ok": int(single_sq <= shear_cap**2 and single_sq <= pull_cap**2
                             and bearing_sq <= bearing_cap**2 and rigid <= pocket_cap),
    })

    bounds("end_single_component_kN", single_sq)
    bounds("end_single_bearing_MPa", bearing_sq)
    limit = min(shear_cap, pull_cap, Q(bearing_cap*projected, 1000))
    bounds("end_single_limit_kN", min(2*limit**2, pocket_cap**2))

    layouts = {"uniform": (1, 1, 1), "graded": (1, 4, 1), "six": (1,) * 5}
    for layout, weights in layouts.items():
        pins = pin_forces(weights, rigid)
        peak = max(pins)
        share = peak / rigid
        pin_limit = min(shear_cap, Q(bearing_cap * projected, 1000)) / share
        tear_limit = 1200 * (1 - Q(len(pins) * hole, sleeve))
        limit = min(pin_limit, tear_limit, pocket_cap)
        prefix = f"end_{layout}_"
        for i, force in enumerate(pins, 1):
            out[f"{prefix}pin{i}_kN"] = force
        out.update({
            prefix + "nominal_peak_kN": nominal * share,
            prefix + "reported_peak_kN": reported * share,
            prefix + "bearing_MPa": peak * 1000 / projected,
            prefix + "pin_limit_kN": pin_limit,
            prefix + "tear_limit_kN": tear_limit,
            prefix + "limit_kN": limit,
            prefix + "nominal_ok": int(nominal <= limit),
            prefix + "reported_ok": int(reported <= limit),
            prefix + "rigid_ok": int(rigid <= limit),
        })
    return out
