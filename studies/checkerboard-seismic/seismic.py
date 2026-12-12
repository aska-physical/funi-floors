"""Separate the drift detailing trigger, eccentric resistance and diaphragm cuts."""

from fractions import Fraction as Q

DRIFT = Q(1, 50)
FLOOR = Q(1, 200)
CASES = (20000, 200000)


def reinforcement(drift, ratio_squared):
    """Nonprestressed screen. Only the direct shear ratio is squared."""
    if any(type(x) not in (int, Q) or x < 0 for x in (drift, ratio_squared)):
        raise ValueError("expected nonnegative rational")
    threshold = 20*(Q(7, 200) - drift)
    return drift > FLOOR and (threshold <= 0 or ratio_squared >= threshold**2)


def bracket(passes, scale, ceiling):
    """Adjacent grid points on either side of a monotone loss of feasibility."""
    a, b = 0, scale*ceiling
    if not passes(Q(a)) or passes(Q(ceiling)):
        raise ValueError("root out of range")
    while b-a > 1:
        middle = (a+b)//2
        if passes(Q(middle, scale)):
            a = middle
        else:
            b = middle
    return Q(a, scale), Q(b, scale)


def diaphragm():
    # Equivalent simply supported 9 m square beam in plan. F = K * drift.
    span, depth, thickness = 9, 9, 55
    stiffness = 20000
    load = stiffness * DRIFT
    reaction = load / 2
    moment = load * span / 8
    tension = moment / depth
    area = thickness * depth * 1000
    shear = 1000*reaction / area
    collector_cap = Q(250)
    chord_cap = Q(360*195800, 250*1000)
    shear_cap = Q(1)
    # Isotropic shear buckling proxy. Enclose pi before squaring.
    coeff = (Q(534, 100) + 4) * 5000 * Q(thickness, 9000)**2 / (12*(1-Q(1, 5)**2))
    buck_lo, buck_hi = (coeff*p**2 for p in (Q(103993, 33102), Q(104348, 33215)))
    if not shear < shear_cap < buck_lo:
        raise ValueError("unresolved diaphragm limit")
    return dict(lateral_kN_per_drift=stiffness, lateral_kN=load, collector_kN=reaction,
                diaphragm_M_kNm=moment, chord_kN=tension, chord_flow_kN_per_m=reaction/depth,
                diaphragm_shear_MPa=shear,
                collector_cap_kN=collector_cap, chord_cap_kN=chord_cap, shear_cap_MPa=shear_cap,
                buckle_lo_MPa=buck_lo, buckle_hi_MPa=buck_hi,
                collector_drift=DRIFT*collector_cap/reaction, chord_drift=DRIFT*chord_cap/tension,
                shear_drift=DRIFT*shear_cap/shear,
                buckle_drift_lo=DRIFT*buck_lo/shear, buckle_drift_hi=DRIFT*buck_hi/shear,
                collector_ok=int(reaction <= collector_cap), chord_ok=int(tension <= chord_cap),
                shear_ok=int(shear <= shear_cap), buckle_ok=int(shear <= buck_lo))


def seismic(rotation):
    if type(rotation) is not int or rotation not in CASES:
        raise ValueError("unknown rotational stiffness")
    d, b, g = 335, 500+335, Q(291, 100)
    phi = Q(3, 4)
    area = 4*b*d
    tributary = 9**2 - Q(b, 1000)**2
    factor = 1000*tributary/area
    ev = g/5
    base = Q(6, 5)*g + ev
    vg = factor * (base + 15)
    size_sq = min(Q(1), 2/(1 + Q(d, 250)))
    concrete_sq = (phi*Q(33, 100))**2 * size_sq * 50
    ratio_sq = vg**2/concrete_sq
    threshold = 20*(Q(7, 200) - DRIFT)
    out = dict(drift=DRIFT, d_mm=d, perimeter_mm=4*b, tributary_m2=tributary, Ev_kPa=ev,
               direct_kN=tributary*(base+15), vg_MPa=vg, phi_vc_MPa2=concrete_sq,
               gravity_ratio_sq=ratio_sq, ratio_trigger=threshold,
               at_trigger=int(reinforcement(DRIFT, threshold**2)),
               reinforcement_required=int(reinforcement(DRIFT, ratio_sq)))
    out["ratio_lo"], out["ratio_hi"] = bracket(lambda r: r*r <= ratio_sq, 10**9, 2)
    out["trigger_q_lo_kPa"], out["trigger_q_hi_kPa"] = bracket(
        lambda q: not reinforcement(DRIFT, (factor*(base+q))**2/concrete_sq), 10**8, 15)
    if ratio_sq < Q(3, 5)**2 or reinforcement(FLOOR, ratio_sq):
        raise ValueError("floor exception not established")
    out["trigger_drift_exclusive"] = FLOOR

    # Separate, hypothetical active collar. The lower bound on the cap branch
    # exceeds the upper bound on the nominal branch (7 < sqrt(50), sqrt(35) < 6).
    offset = phi*(Q(3, 10)*Q(38, 10) + Q(480000, area))
    radical = phi*Q(29, 100)
    if offset + 6*radical >= phi*(Q(66, 100)*7 + Q(240000, area)):
        raise ValueError("unresolved collar branch")

    def resisted(stress):
        return stress <= offset or (stress-offset)**2 <= 35*radical**2

    jc = Q(d*b**3 + b*d**3, 6) + Q(d*b**3, 2)
    gamma = Q(2, 5)
    rate = gamma * 10**6 * b / (2*jc)
    moment = rotation * DRIFT
    peak = vg + rate*moment
    # An independent gravity-only check with the repository's rack pattern.
    gravity = factor*(Q(6, 5)*g + Q(8, 5)*15)
    rack = Q(7, 100)*Q(4, 5)*15*9*Q(17, 2)**2
    out.update(Jc_mm4=jc, gamma_v=gamma, drift_M_kNm=moment, transferred_M_kNm=gamma*moment,
               peak_MPa=peak, collar_offset_MPa=offset, collar_radical_MPa2=35*radical**2,
               eccentric_ok=int(resisted(peak)), rack_M_kNm=rack, gravity_MPa=gravity,
               rack_peak_MPa=gravity + rate*rack, concentric_ok=int(resisted(gravity)),
               rack_ok=int(resisted(gravity + rate*rack)))
    out["ecc_drift_lo"], out["ecc_drift_hi"] = bracket(
        lambda drift: resisted(vg + rate*rotation*drift), 10**9, 1)
    out["switch_K_lo"], out["switch_K_hi"] = bracket(
        lambda k: resisted(vg + rate*k*FLOOR), 1000, 300000)
    out.update(diaphragm())
    first = out["ecc_drift_hi"] < FLOOR
    if not (first or out["ecc_drift_lo"] > FLOOR):
        raise ValueError("ambiguous mode order")
    if not FLOOR < out["collector_drift"] < out["shear_drift"] < out["buckle_drift_lo"]:
        raise ValueError("diaphragm order")
    if not out["buckle_drift_hi"] < out["chord_drift"]:
        raise ValueError("chord order")
    # The first strength limit is the earlier of the collector and the collar.
    for side in ("lo", "hi"):
        out["strength_switch_K_" + side] = out["switch_K_" + side]*FLOOR/out["collector_drift"]
    if out["ecc_drift_lo"] <= out["collector_drift"] <= out["ecc_drift_hi"]:
        raise ValueError("unresolved first strength limit")
    out["collar_before_collector"] = int(out["ecc_drift_hi"] < out["collector_drift"])
    out["eccentric_first"] = int(first)
    return out
