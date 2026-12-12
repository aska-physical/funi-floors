/* Bound each radical first, then propagate the endpoints monotonically.
   Accept a coarser grid cell only if it encloses the whole interval. */
static Cell grid(Q lo, Q hi, I scale)
{
    need(cmp(lo, i(0)) > 0 && cmp(hi, lo) > 0);
    Q scaled = mul(lo, i(scale));
    I start = scaled.n / scaled.d;
    Cell c = {q(start, scale), q(checked_add(start, 1), scale)};
    need(cmp(c.hi, hi) >= 0);
    return c;
}

static int trigger(Q drift, Q ratio2)
{
    if (cmp(drift, q(1, 200)) <= 0)
        return 0;
    Q margin = sub(q(7, 200), drift);
    return margin.n <= 0 || cmp(divide(ratio2, i(400)), sq(margin)) >= 0;
}

static int inside(Q stress, Cell capacity)
{
    if (cmp(stress, capacity.lo) <= 0)
        return 1;
    need(cmp(stress, capacity.hi) > 0);
    return 0;
}

static Q diaphragm(Q drift, Q floor_drift)
{
    Q stiffness = i(20000), load = mul(stiffness, drift);
    Q w = divide(load, i(9)), reaction = mul(w, q(9, 2));
    Q moment = mul(q(9, 2), sub(reaction, mul(w, q(9, 4))));
    Q chord = divide(moment, i(9)), area = i(9000*55);
    Q shear = divide(mul(i(1000), reaction), area);
    Q collector_cap = i(250), chord_cap = mul(i(360), mul(i(195800), q(4, 1000000)));
    Q shear_cap = i(1);
    Q rigidity = divide(mul(i(5000), mul(i(55), sq(i(55)))), mul(i(12), sub(i(1), sq(q(1, 5)))));
    Q scale = divide(mul(q(934, 100), rigidity), mul(i(55), sq(i(9000))));
    Cell buckle = {mul(scale, sq(q(103993, 33102))), mul(scale, sq(q(104348, 33215)))};
    field("lateral_kN_per_drift", stiffness);
    field("lateral_kN", load);
    field("collector_kN", reaction);
    field("diaphragm_M_kNm", moment);
    field("chord_kN", chord);
    field("chord_flow_kN_per_m", divide(reaction, i(9)));
    field("diaphragm_shear_MPa", shear);
    field("collector_cap_kN", collector_cap);
    field("chord_cap_kN", chord_cap);
    field("shear_cap_MPa", shear_cap);
    field("buckle_lo_MPa", buckle.lo);
    field("buckle_hi_MPa", buckle.hi);

    Q dc = divide(mul(i(2), collector_cap), stiffness);
    Q dt = divide(mul(i(8), chord_cap), stiffness);
    Q ds = divide(area, mul(i(500), stiffness));
    Q dl = mul(ds, buckle.lo), du = mul(ds, buckle.hi);
    need(cmp(floor_drift, dc) < 0 && cmp(dc, ds) < 0 && cmp(ds, dl) < 0 && cmp(du, dt) < 0);
    field("collector_drift", dc);
    field("chord_drift", dt);
    field("shear_drift", ds);
    field("buckle_drift_lo", dl);
    field("buckle_drift_hi", du);
    field("collector_ok", i(cmp(drift, dc) <= 0));
    field("chord_ok", i(cmp(drift, dt) <= 0));
    field("shear_ok", i(cmp(drift, ds) <= 0));
    field("buckle_ok", i(inside(shear, buckle)));
    return dc;
}

static void seismic(Q stiffness)
{
    Q d = i(335), b = add(i(500), d), perimeter = mul(i(4), b);
    Q area = mul(perimeter, d), drift = q(2, 100), floor_drift = q(1, 200);
    Q trib = sub(i(81), sq(divide(b, i(1000))));
    Q g = q(291, 100), ev = divide(g, i(5)), base = add(mul(q(6, 5), g), ev);
    Q force = mul(trib, add(base, i(15))), vg = divide(mul(force, i(1000)), area);
    Q phi = q(3, 4);
    Q size2 = divide(i(500), add(i(250), d));
    need(cmp(size2, i(1)) < 0);
    Q concrete2 = mul(mul(size2, i(50)), sq(mul(phi, q(33, 100))));
    Q ratio2 = divide(sq(vg), concrete2), threshold = sub(q(7, 10), mul(i(20), drift));
    field("drift", drift);
    field("d_mm", d);
    field("perimeter_mm", perimeter);
    field("tributary_m2", trib);
    field("Ev_kPa", ev);
    field("direct_kN", force);
    field("vg_MPa", vg);
    field("phi_vc_MPa2", concrete2);
    field("gravity_ratio_sq", ratio2);
    field("ratio_trigger", threshold);
    field("at_trigger", i(trigger(drift, sq(threshold))));
    field("reinforcement_required", i(trigger(drift, ratio2)));
    Cell ratio = root_cell(ratio2, 1000000000);
    field("ratio_lo", ratio.lo);
    field("ratio_hi", ratio.hi);
    Q pressure_factor = divide(mul(threshold, area), mul(i(1000), trib));
    Cell concrete = root_cell(concrete2, 1000000000000LL);
    Cell pressure = grid(sub(mul(pressure_factor, concrete.lo), base),
                         sub(mul(pressure_factor, concrete.hi), base), 100000000);
    field("trigger_q_lo_kPa", pressure.lo);
    field("trigger_q_hi_kPa", pressure.hi);
    need(!trigger(floor_drift, ratio2) && cmp(ratio.lo, q(3, 5)) > 0);
    field("trigger_drift_exclusive", floor_drift);

    Q jc = mul(divide(mul(d, b), i(6)), add(mul(i(4), sq(b)), sq(d)));
    Q gamma = sub(i(1), divide(i(1), add(i(1), q(2, 3))));
    Q rate = divide(mul(mul(i(500000), gamma), b), jc);
    Q moment = mul(stiffness, drift), peak = add(vg, mul(rate, moment));
    Q a = mul(phi, add(q(114, 100), divide(i(480000), area)));
    Q r2 = mul(i(35), sq(mul(phi, q(29, 100))));
    Cell r = root_cell(r2, 1000000000000LL);
    Cell capacity = {add(a, r.lo), add(a, r.hi)};
    Q cap_min = mul(phi, add(mul(q(66, 100), i(7)), divide(i(240000), area)));
    need(cmp(capacity.hi, cap_min) < 0);
    field("Jc_mm4", jc);
    field("gamma_v", gamma);
    field("drift_M_kNm", moment);
    field("transferred_M_kNm", mul(gamma, moment));
    field("peak_MPa", peak);
    field("collar_offset_MPa", a);
    field("collar_radical_MPa2", r2);
    field("eccentric_ok", i(inside(peak, capacity)));

    Q rack = mul(q(7, 100), mul(i(12*9), sq(sub(i(9), q(500, 1000)))));
    Q grav = divide(mul(mul(i(1000), trib), add(mul(q(6, 5), g), i(24))), area);
    Q combined = add(grav, mul(rate, rack));
    field("rack_M_kNm", rack);
    field("gravity_MPa", grav);
    field("rack_peak_MPa", combined);
    field("concentric_ok", i(inside(grav, capacity)));
    field("rack_ok", i(inside(combined, capacity)));

    Q ml = divide(sub(capacity.lo, vg), rate), mh = divide(sub(capacity.hi, vg), rate);
    Cell limit = grid(divide(ml, stiffness), divide(mh, stiffness), 1000000000);
    Cell change = grid(divide(ml, floor_drift), divide(mh, floor_drift), 1000);
    field("ecc_drift_lo", limit.lo);
    field("ecc_drift_hi", limit.hi);
    field("switch_K_lo", change.lo);
    field("switch_K_hi", change.hi);
    Q collector = diaphragm(drift, floor_drift);
    Q scale = divide(floor_drift, collector);
    field("strength_switch_K_lo", mul(scale, change.lo));
    field("strength_switch_K_hi", mul(scale, change.hi));
    need(cmp(limit.hi, collector) < 0 || cmp(limit.lo, collector) > 0);
    field("collar_before_collector", i(cmp(limit.hi, collector) < 0));
    int first = cmp(stiffness, change.hi) >= 0;
    need(first ? cmp(limit.hi, floor_drift) < 0 :
         cmp(stiffness, change.lo) <= 0 && cmp(limit.lo, floor_drift) > 0);
    field("eccentric_first", i(first));
}
