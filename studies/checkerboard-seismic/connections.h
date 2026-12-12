/* Independent equilibrium checks. All forces in kN, lengths in mm except
   the span, cassette width and rise in the pressure-to-force conversions. */
static void force_bounds(const char *label, Q squared)
{
    Cell bounds = root_cell(squared, 1000);
    named(label, "lo", bounds.lo);
    named(label, "hi", bounds.hi);
}

static int web_area(Q shear2, Q concrete, Q per_area)
{
    /* Capacity = sqrt(2) (concrete + area * per_area).
       Maintain a failing and a passing integer endpoint. */
    int lo = 0, hi = 65;
    Q target = divide(shear2, i(2));
    need(cmp(sq(concrete), target) < 0);
    need(cmp(sq(add(concrete, mul(i(hi), per_area))), target) >= 0);
    while (hi - lo > 1) {
        int mid = lo + (hi - lo) / 2;
        if (cmp(sq(add(concrete, mul(i(mid), per_area))), target) < 0)
            lo = mid;
        else
            hi = mid;
    }
    return hi;
}

static void web_checks(Q permanent, Q live)
{
    /* Factored line loads. Cut the left quarter from a free body, using
       the full or the patterned left support reaction as appropriate. */
    Q wl = mul(i(3), add(permanent, live)), wr = mul(i(3), permanent);
    Q left = mul(q(9, 8), add(mul(i(3), wl), wr));
    Q quarter = mul(q(9, 4), wl);
    Q full = sub(mul(q(9, 2), wl), quarter);
    Q half = sub(left, quarter);
    Q skew = sub(mul(i(2), quarter), left);
    need(cmp(add(half, skew), full) == 0);

    /* Equal force in two active legs on each of four ribs. */
    Q shear2 = sq(full), leg2 = divide(mul(i(2), shear2), sq(i(8)));
    Q phi = q(3, 4);
    Q unit = mul(phi, mul(q(195800, 1000), q(4, 1000)));
    Q leg = mul(i(65), unit);
    Q per_area = mul(i(4), unit);
    /* Factor sqrt(50) = 5 sqrt(2) before combining the contributions. */
    Q area = mul(i(8), mul(i(65), i(48)));
    Q concrete = mul(mul(phi, area), mul(q(17, 100), q(5, 1000)));
    Q bare2 = mul(i(2), sq(concrete));
    Q braced2 = mul(i(2), sq(add(concrete, mul(i(4), leg))));
    Q opening = add(i(200), mul(i(2), i(48)));

    field("web_full_kN", full);
    field("web_antisym_kN", skew);
    field("web_half_kN", half);
    field("web_leg_kN2", leg2);
    field("web_leg_cap_kN", leg);
    field("web_concrete_kN2", bare2);
    field("web_braced_kN2", braced2);
    field("web_concrete_ok", i(cmp(shear2, bare2) <= 0));
    field("web_legs_only_ok", i(cmp(leg2, sq(leg)) <= 0));
    field("web_braced_ok", i(cmp(shear2, braced2) <= 0));
    field("web_min_area_mm2", i(web_area(shear2, concrete, per_area)));
    field("web_min_area_legs_only_mm2", i(web_area(shear2, i(0), per_area)));
    field("web_required_depth_mm", opening);
    field("web_local_fit", i(cmp(opening, sub(i(115), i(55))) <= 0));
    field("web_corner_fit", i(cmp(opening, sub(i(380), i(55))) <= 0));
    force_bounds("web_leg_kN", leg2);
    force_bounds("web_concrete_kN", bare2);
    force_bounds("web_braced_kN", braced2);
}

static void end_field(const char *layout, const char *quantity, Q value)
{
    char key[64];
    int n = snprintf(key, sizeof key, "end_%s_%s", layout, quantity);
    need(n > 0 && (size_t)n < sizeof key);
    field(key, value);
}

/* Solve the symmetric Volkersen equations at unit force by reflection.
   t[j] denotes cumulative transferred force after j pins. The middle
   value is 1/2. Eliminate t[2] for six pins. Check every equation again
   after reflection, including the middle equation. */
static void end_layout(const char *name, int pins, const int weights[],
                       Q nominal, Q reported, Q rigid, Q pocket)
{
    Q lambda[6], diag[6], t[7];
    need(pins == 4 || pins == 6);
    Q total = i(0);
    for (int j = 1; j < pins; ++j)
        total = add(total, i(weights[j - 1]));
    for (int j = 1; j < pins; ++j) {
        lambda[j] = divide(mul(i(4), i(weights[j - 1])), total);
        diag[j] = mul(i(2), add(i(1), lambda[j]));
    }
    t[0] = i(0);
    t[pins / 2] = q(1, 2);
    if (pins == 4) {
        t[1] = divide(add(t[2], lambda[1]), diag[1]);
    } else {
        Q det = sub(mul(diag[1], diag[2]), i(1));
        t[1] = divide(add(add(t[3], lambda[2]), mul(diag[2], lambda[1])), det);
        t[2] = sub(mul(diag[1], t[1]), lambda[1]);
    }
    for (int j = 0; j < pins / 2; ++j)
        t[pins - j] = sub(i(1), t[j]);
    for (int j = 1; j < pins; ++j) {
        Q neighbors = add(t[j - 1], t[j + 1]);
        need(cmp(mul(diag[j], t[j]), add(neighbors, lambda[j])) == 0);
    }

    static const char *const labels[] = {
        "pin1_kN", "pin2_kN", "pin3_kN", "pin4_kN", "pin5_kN", "pin6_kN"
    };
    Q peak = i(0), balance = i(0);
    for (int j = 0; j < pins; ++j) {
        Q share = sub(t[j + 1], t[j]);
        need(cmp(share, i(0)) > 0);
        if (cmp(share, peak) > 0)
            peak = share;
        Q force = mul(share, rigid);
        balance = add(balance, force);
        end_field(name, labels[j], force);
    }
    need(cmp(balance, rigid) == 0);

    Q area = mul(i(40), i(65));
    Q bearing_cap = mul(q(100, 1000), area);
    Q pin = divide(cmp(bearing_cap, i(260)) < 0 ? bearing_cap : i(260), peak);
    Q ligament = sub(i(400), mul(i(pins), i(40)));
    Q tear = mul(i(1200), divide(ligament, i(400)));
    Q limit = cmp(pin, tear) < 0 ? pin : tear;
    if (cmp(pocket, limit) < 0)
        limit = pocket;
    end_field(name, "nominal_peak_kN", mul(peak, nominal));
    end_field(name, "reported_peak_kN", mul(peak, reported));
    end_field(name, "bearing_MPa", divide(mul(i(1000), mul(peak, rigid)), area));
    end_field(name, "pin_limit_kN", pin);
    end_field(name, "tear_limit_kN", tear);
    end_field(name, "limit_kN", limit);
    end_field(name, "nominal_ok", i(cmp(nominal, limit) <= 0));
    end_field(name, "reported_ok", i(cmp(reported, limit) <= 0));
    end_field(name, "rigid_ok", i(cmp(rigid, limit) <= 0));
}

static void connections(void)
{
    Q permanent = mul(q(6, 5), q(291, 100));
    Q live = mul(q(8, 5), i(15));
    web_checks(permanent, live);

    Q nominal = i(700), reported = divide(q(285682, 100), i(4));
    Q line = mul(i(3), add(permanent, live));
    Q thrust = divide(mul(line, sq(i(9))), mul(i(8), q(285, 1000)));
    Q rigid = divide(thrust, i(4));
    Q bonded_area = mul(i(2), mul(i(115), i(400)));
    Q pocket = mul(q(8, 1000), bonded_area);

    /* Independent component limits for the single inclined draft pin. */
    Q shear2 = divide(sq(rigid), i(2)), pull2 = sub(sq(rigid), shear2);
    Q area = mul(i(40), i(65));
    Q bearing2 = mul(shear2, sq(divide(i(1000), area)));
    int single = cmp(shear2, sq(i(260))) <= 0 && cmp(pull2, sq(i(260))) <= 0
              && cmp(bearing2, sq(i(100))) <= 0 && cmp(rigid, pocket) <= 0;

    field("end_nominal_kN", nominal);
    field("end_reported_kN", reported);
    field("end_rigid_kN", rigid);
    field("end_dowel_shortfall_kN", sub(nominal, i(480)));
    field("end_pocket_cap_kN", pocket);
    field("end_pocket_required_MPa", divide(mul(i(1000), rigid), bonded_area));
    field("end_single_shear_kN2", shear2);
    field("end_single_pull_kN2", pull2);
    field("end_single_bearing_MPa2", bearing2);
    field("end_single_ok", i(single));
    force_bounds("end_single_component_kN", pull2);
    force_bounds("end_single_bearing_MPa", bearing2);
    Q pin_limit2 = mul(i(2), sq(i(260)));
    need(cmp(mul(area, q(100, 1000)), i(260)) == 0 && cmp(sq(pocket), pin_limit2) > 0);
    force_bounds("end_single_limit_kN", pin_limit2);

    end_layout("uniform", 4, (int[]){1, 1, 1}, nominal, reported, rigid, pocket);
    end_layout("graded", 4, (int[]){1, 4, 1}, nominal, reported, rigid, pocket);
    end_layout("six", 6, (int[]){1, 1, 1, 1, 1}, nominal, reported, rigid, pocket);
}
