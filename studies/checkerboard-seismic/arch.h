/* Split into a funicular mean line load and a self-equilibrated
   antisymmetric bending field. Use kN, m and mm for section dimensions. */
static Q panel(const char *label, Q left, Q right)
{
    Q mean = mul(q(3, 2), add(left, right));
    Q skew = mul(q(27, 8), sub(left, right));
    Q reaction = mul(mean, q(9, 2));
    Q thrust = divide(mul(mean, q(81, 8)), q(285, 1000));
    Q ra = add(reaction, skew), rb = sub(reaction, skew);
    need(cmp(add(ra, rb), mul(i(9), mean)) == 0);
    named(label, "RA_kN", ra);
    named(label, "RB_kN", rb);
    named(label, "H_kN", thrust);

    const char *moments[] = {"M1_kNm", "M2_kNm", "M3_kNm"};
    const char *offsets[] = {"e1_mm", "e2_mm", "e3_mm"};
    for (int j = 0; j < 3; ++j) {
        Q m = mul(mul(q(9, 8), skew), i(1-j));
        /* Check against the free body on the nearer side of the cut. */
        Q x = j == 1 ? q(9, 2) : q(9, 4);
        Q w = mul(i(3), j == 2 ? right : left);
        Q beam = mul(x, sub(j == 2 ? rb : ra, mul(q(1, 2), mul(x, w))));
        Q height = mul(q(285, 1000), j == 1 ? i(1) : q(3, 4));
        need(cmp(sub(beam, mul(height, thrust)), m) == 0);
        named(label, moments[j], m);
        named(label, offsets[j], divide(mul(i(1000), m), thrust));
    }
    return thrust;
}

static void crossing(const char *label, Q pressure)
{
    need(cmp(pressure, i(0)) > 0);
    /* Independent search on the integer pressure lattice. */
    int first = 1;
    while (first < 100 && cmp(i(first), pressure) <= 0)
        ++first;
    need(first < 100);
    named(label, "critical_q_over_g", divide(pressure, q(291, 100)));
    named(label, "first_kPa", i(first));
    named(label, "ok", i(first > 15));
}

static Q key_count(Q force, Q capacity)
{
    Q n = i(1);
    while (cmp(mul(n, capacity), force) < 0)
        n = add(n, i(1));
    return n;
}

static void seams(Q k, Q half_thrust)
{
    Q shear = mul(i(55), q(400*2, 1000)), bearing = mul(i(25), q(400*5, 1000));
    Q cap = cmp(shear, bearing) < 0 ? shear : bearing;
    Q v = mul(q(27, 8), i(15));
    field("key_shear_kN", shear);
    field("key_bearing_kN", bearing);
    field("key_reference_kN", v);
    field("key_V_over_H", divide(v, half_thrust));
    field("key_uniform_kN", i(0));

    const char *cases[] = {"pair_half", "pair_full", "three"};
    Q fractions[] = {q(1, 4), q(1, 2), q(1, 3)};
    for (int j = 0; j < 3; ++j) {
        Q flow = mul(i(45), fractions[j]), force = mul(q(9, 2), flow);
        named(cases[j], "flow_kN_per_m", flow);
        named(cases[j], "force_kN", force);
        Q m_left = mul(sub(mul(i(2), v), force), q(9, 16));
        named(cases[j], "residual_M_kNm", m_left);
        named(cases[j], "residual_e_mm", divide(mul(i(1000), m_left), half_thrust));
        named(cases[j], "min_keys", key_count(force, cap));
        named(cases[j], "min_keys_uls", key_count(mul(q(8, 5), force), cap));
        crossing(cases[j], divide(mul(i(15), cap), force));
    }
    /* Transferring P per half reduces the maximum moment by PL/16. */
    Q loss = mul(q(9, 16), cap);
    Q m = mul(q(9, 8), v);
    Q kern_moment = mul(half_thrust, divide(k, i(1000)));
    field("pair_required_kN", divide(sub(m, kern_moment), q(9, 16)));
    Q dead_fraction = divide(q(291, 100), add(q(291, 100), q(15, 2)));
    Q dead_moment = mul(dead_fraction, kern_moment);
    Q slope = divide(add(sub(m, kern_moment), dead_moment), i(15));
    crossing("pair_joint", divide(add(loss, dead_moment), slope));
}

static void arch(void)
{
    Q g = q(291, 100), total = add(g, i(15));
    field("span_m", i(9));
    field("width_m", i(3));
    field("rise_m", q(285, 1000));
    field("permanent_kPa", g);
    field("live_kPa", i(15));
    Q uniform = panel("uniform", total, total);
    Q half = panel("half", total, g);
    need(cmp(panel("mirror", g, total), half) == 0);

    Q flange = i(3000*55), webs = i(4*65*60);
    Q area = add(flange, webs);
    Q y = divide(add(mul(flange, q(55, 2)), mul(webs, i(85))), area);
    Q inertia = add(mul(flange, add(q(55*55, 12), sq(sub(y, q(55, 2))))),
                    mul(webs, add(q(60*60, 12), sq(sub(i(85), y)))));
    Q bottom = divide(inertia, mul(area, sub(i(115), y)));
    Q top = divide(inertia, mul(area, y));
    field("area_mm2", area);
    field("centroid_mm", y);
    field("inertia_mm4", inertia);

    Q h0 = sub(mul(i(2), half), uniform), dh = divide(sub(half, h0), i(15));
    Q dm = q(3*81*1000, 64); /* kN mm per kPa */
    Q peak = divide(mul(i(15), dm), half);
    field("shell_e_over_h", divide(peak, i(55)));
    field("rib_e_over_h", divide(peak, i(115)));
    const char *names[] = {"t_bottom", "t_top", "shell", "rib", "shell_edge", "rib_edge"};
    Q limits[] = {bottom, top, q(55, 6), q(115, 6), q(55, 2), q(115, 2)};
    for (int j = 0; j < 6; ++j) {
        Q k = limits[j];
        named(names[j], "limit_mm", k);
        crossing(names[j], divide(mul(h0, k), sub(dm, mul(dh, k))));
        if (cmp(peak, k) > 0) {
            /* Search directly on the ascending branch of the moment parabola. */
            I lo = 0, hi = checked_mul(2250, 1000000);
            while (checked_sub(hi, lo) > 1) {
                I mid = checked_add(lo, hi) / 2;
                Q t = q(mid, 2250000000LL);
                Q offset = mul(peak, mul(t, sub(i(2), t)));
                if (cmp(offset, k) < 0)
                    lo = mid;
                else
                    hi = mid;
            }
            Q radius2 = mul(sq(i(2250)), divide(sub(peak, k), peak));
            named(names[j], "radius_sq_mm2", radius2);
            named(names[j], "onset_lo_mm", q(lo, 1000000));
            named(names[j], "onset_hi_mm", q(hi, 1000000));
        }
    }
    Q allowed = mul(i(50), q(45, 100)), factor = divide(i(1000), area);
    field("uniform_MPa", mul(factor, uniform));
    field("half_max_MPa", mul(factor, add(half, divide(mul(dm, i(15)), bottom))));
    field("service_limit_MPa", allowed);
    field("half_min_MPa", mul(factor, sub(half, divide(mul(dm, i(15)), bottom))));
    crossing("compression", divide(sub(divide(allowed, factor), h0), add(dh, divide(dm, bottom))));
    seams(bottom, half);
}
