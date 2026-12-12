"""Crown-hinged arch, section stresses and balanced interface loads."""

from fractions import Fraction as Q
from math import isqrt

L, B, F, G, LIVE = 9, 3, Q(285, 1000), Q(291, 100), Q(15)


def require(condition, message):
    if not condition:
        raise ValueError(message)


def section(x, left, right):
    """Return (RA, RB, H, M, e) in kN and m at any rational station."""
    require(all(type(v) in (Q, int) for v in (x, left, right)), "exact inputs required")
    require(0 <= x <= L and min(left, right) >= 0, "invalid station or pressure")
    x = Q(x)
    a, b = B * (G + left), B * (G + right)
    ra, rb = L * (3*a + b) / 8, L * (a + 3*b) / 8
    thrust = (a + b) * L**2 / (16 * F)
    z = 4 * F * x * (L - x) / L**2
    beam = ra*x - a*x*x/2 + (a-b)*max(Q(0), x-Q(L, 2))**2/2
    moment = beam - thrust*z
    return ra, rb, thrust, moment, moment / thrust


def arch():
    out = dict(span_m=L, width_m=B, rise_m=F, permanent_kPa=G, live_kPa=LIVE)
    for label, left, right in (("uniform", LIVE, LIVE), ("half", LIVE, 0), ("mirror", 0, LIVE)):
        ra, rb, h, m, _ = section(Q(L, 4), left, right)
        require(ra + rb == B*L*(G + (left + right)/2), "vertical equilibrium")
        require(rb*L == B*L**2*(4*G + left + 3*right)/8, "moment equilibrium")
        require(m == B*(left-right)*L**2/64, "quarter moment")
        out.update({label + "_RA_kN": ra, label + "_RB_kN": rb, label + "_H_kN": h})
        for j in range(1, 4):
            _, _, _, mj, ej = section(Q(j*L, 4), left, right)
            require(mj == (2-j)*m and ej*h == mj, "signed thrust line")
            out[f"{label}_M{j}_kNm"] = mj
            out[f"{label}_e{j}_mm"] = 1000*ej

    # Integrate the T-section about its centroid, measured from the flange top.
    area = 3000*55 + 4*65*60
    y = Q(3000*55**2 + 4*65*(115**2 - 55**2), 2*area)
    inertia = Q(3000*55**3 + 4*65*(115**3 - 55**3), 3) - area*y*y
    bottom, top = inertia/(area*(115-y)), inertia/(area*y)
    out.update(area_mm2=area, centroid_mm=y, inertia_mm4=inertia)
    eccentricity = out["half_e1_mm"]

    out["shell_e_over_h"] = eccentricity / 55
    out["rib_e_over_h"] = eccentricity / 115

    def switch(name, pressure):
        # Equality passes. Certify both neighbors on the nonnegative 1 kPa grid.
        first = pressure // 1 + 1
        require(first-1 <= pressure < first, "nonminimal witness")
        out[name + "_critical_q_over_g"] = pressure / G
        out[name + "_first_kPa"] = first
        out[name + "_ok"] = int(LIVE <= pressure)

    for name, limit in (("t_bottom", bottom), ("t_top", top), ("shell", Q(55, 6)),
                        ("rib", Q(115, 6)), ("shell_edge", Q(55, 2)), ("rib_edge", Q(115, 2))):
        critical = 8*G*limit / (1000*F - 4*limit)
        out[name + "_limit_mm"] = limit
        switch(name, critical)
        require(1000*section(Q(L, 4), critical, 0)[4] == limit, "kern root")
        require((eccentricity <= limit) == (LIVE <= critical), "kern sense")
        if limit < eccentricity:
            # Half-width of the exceedance zone centered on the quarter point.
            radius2 = (1 - limit/eccentricity) * (250*L)**2
            ticks = isqrt((radius2*10**12) // 1)
            out[name + "_radius_sq_mm2"] = radius2
            out[name + "_onset_lo_mm"] = 250*L - Q(ticks+1, 10**6)
            out[name + "_onset_hi_mm"] = 250*L - Q(ticks, 10**6)

    # Largest compressive stress occurs at the bottom in the negative quarter.
    thrust_rate = B*L**2/(8*F)
    base = 1000*thrust_rate*G/area
    slope = (500*thrust_rate + Q(10**6*B*L**2, 64)/bottom)/area
    limit = Q(45, 100)*50
    out.update(uniform_MPa=1000*out["uniform_H_kN"]/area,
               half_max_MPa=base + slope*LIVE, service_limit_MPa=limit)
    out["half_min_MPa"] = 2000*out["half_H_kN"]/area - out["half_max_MPa"]
    switch("compression", (limit-base)/slope)
    require(out["uniform_MPa"] <= limit < out["half_max_MPa"], "compression control")

    # Per longitudinal seam and half span, with equally shared discrete keys.
    shear, bearing = Q(55*400*2, 1000), Q(25*400*5, 1000)
    capacity = min(shear, bearing)
    v = B*L*LIVE/8
    require(v == (out["half_RA_kN"] - out["mirror_RA_kN"])/2, "reaction imbalance")
    require(v*L == 8*out["half_M1_kNm"], "key invariant")
    out.update(key_shear_kN=shear, key_bearing_kN=bearing, key_reference_kN=v,
               key_V_over_H=v/out["half_H_kN"], key_uniform_kN=0)
    for name, divisor in (("pair_half", 8), ("pair_full", 4), ("three", 6)):
        flow = B*LIVE*2/divisor
        force = flow*L/2
        out[name + "_flow_kN_per_m"] = flow
        out[name + "_force_kN"] = force
        _, _, thrust, residual, offset = section(Q(L, 4), LIVE-flow/B, flow/B)
        require(thrust == out["half_H_kN"] and residual == out["half_M1_kNm"] - force*L/16,
                "redistribution equilibrium")
        out[name + "_residual_M_kNm"] = residual
        out[name + "_residual_e_mm"] = 1000*offset
        out[name + "_min_keys"] = -(-force // capacity)
        out[name + "_min_keys_uls"] = -(-Q(8, 5)*force // capacity)
        switch(name, capacity*divisor/(B*L))

    # The middle panel of L/R/L receives two equal transfers on each half.
    flow = out["three_flow_kN_per_m"]
    require(B*LIVE-flow == 2*flow, "three-panel equalization")
    # Smallest pair transfer that keeps both T-section extreme fibers in compression.
    required = B*L*LIVE/4
    required *= 1 - bottom/eccentricity
    out["pair_required_kN"] = required
    switch("pair_joint", (4*capacity*1000*F/(B*L) + 8*bottom*G)/(1000*F-4*bottom))
    require(required > capacity and out["pair_joint_ok"] == 0, "pair control")
    return out
