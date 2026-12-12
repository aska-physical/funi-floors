/* Compatible elastic tie. The bounds use monotonicity of each expression
   over the indicated ranges and round away from the enclosed values. */
typedef struct { Q lo, hi; } TieRange;
enum { TIE_SCALE = 1000000000 };

static Q tie_round(Q value, int up)
{
    Q ticks = mul(i(TIE_SCALE), value);
    I whole = ticks.n / ticks.d;
    I rem = ticks.n % ticks.d;
    I change = up ? (rem > 0) : -(rem < 0);
    return q(checked_add(whole, change), TIE_SCALE);
}

static TieRange tie_pair(const char *name, Q lower, Q upper)
{
    need(cmp(lower, upper) <= 0);
    TieRange out = {tie_round(lower, 0), tie_round(upper, 1)};
    char key[48];
    for (int up = 0; up < 2; ++up) {
        int n = snprintf(key, sizeof key, "tied_%s_%s", name, up ? "hi" : "lo");
        need(n > 0 && (size_t)n < sizeof key);
        field(key, up ? out.hi : out.lo);
    }
    return out;
}

static TieRange tie_exp(void)
{
    /* 2 * (175 - 50) / 58 = 125/29. Work directly in integer ticks.
       Beyond term 25 the ratio is bounded above by 125/(29*26). */
    I a = TIE_SCALE, b = TIE_SCALE, lo = a, hi = b;
    for (int n = 1; n <= 24; ++n) {
        I d = checked_mul(29, n);
        a = checked_mul(a, 125) / d;
        b = checked_add(checked_mul(b, 125), checked_sub(d, 1)) / d;
        lo = checked_add(lo, a);
        hi = checked_add(hi, b);
    }
    Q next = mul(q(b, TIE_SCALE), q(125, 29 * 25));
    Q tail = divide(next, sub(i(1), q(125, 29 * 26)));
    return tie_pair("exp", q(lo, TIE_SCALE), add(q(hi, TIE_SCALE), tail));
}

static TieRange tie_sqrt50(void)
{
    I a = checked_mul(7, TIE_SCALE), b = checked_mul(8, TIE_SCALE);
    I target = checked_mul(50, checked_mul(TIE_SCALE, TIE_SCALE));
    while (checked_sub(b, a) > 1) {
        I m = checked_add(a, b) / 2;
        if (checked_mul(m, m) < target)
            a = m;
        else
            b = m;
    }
    Q lo = q(a, TIE_SCALE), hi = q(b, TIE_SCALE);
    need(cmp(sq(lo), i(50)) < 0 && cmp(sq(hi), i(50)) >= 0);
    return tie_pair("sqrt50", lo, hi);
}

static Q tie_prestress(Q exponential)
{
    Q fraction = sub(i(1), divide(i(2), add(i(1), exponential)));
    return mul(mul(i(4 * 980), q(435, 1000)), fraction);
}

static TieRange tie_thrust(const char *name, Q pressure, TieRange p, TieRange chi)
{
    Q rigid = divide(mul(pressure, i(3 * 9 * 9)), mul(i(8), q(285, 1000)));
    /* H = P + (Hr - P)/(1 + chi). The derivative in P is positive,
       and the derivative in chi has the sign of P - Hr. */
    Q small = cmp(p.lo, rigid) > 0 ? chi.lo : chi.hi;
    Q large = cmp(p.hi, rigid) > 0 ? chi.hi : chi.lo;
    Q lo = add(p.lo, divide(sub(rigid, p.lo), add(i(1), small)));
    Q hi = add(p.hi, divide(sub(rigid, p.hi), add(i(1), large)));
    need(cmp(lo, i(0)) > 0);
    return tie_pair(name, lo, hi);
}

static Q tie_gate(Q lower, Q upper, Q limit)
{
    int pass = cmp(upper, limit) <= 0;
    need(pass || cmp(lower, limit) > 0);
    return i(pass);
}

static void tied(void)
{
    /* Compute mass from one metre of cassette and divide by its width. */
    Q concrete = add(mul(i(3000), i(55)), mul(i(4 * 65), i(220)));
    Q ties = add(mul(i(360), i(1600)), mul(i(980), i(7800)));
    Q kg_per_m = add(mul(concrete, i(2400)), mul(i(4), ties));
    Q mass = add(q(64, 10), divide(kg_per_m, i(3000000)));
    Q g = add(i(1), mul(mass, q(980665, 100000000)));
    field("tied_mass_kg_m2", mass);
    field("tied_g_kPa", g);
    TieRange exponential = tie_exp();
    TieRange root = tie_sqrt50();

    Q i12 = add(mul(i(4 * 65 * 115), sq(i(115))), mul(i(3000 * 55), sq(i(55))));
    Q ea = mul(i(4), add(mul(i(360), i(195800)), mul(i(980), i(165000))));
    Q factor = divide(mul(i(15 * 4700), i12), mul(i(8 * 12), mul(sq(i(285)), ea)));
    TieRange chi = tie_pair("chi", mul(factor, root.lo), mul(factor, root.hi));
    TieRange p = tie_pair("P_kN", tie_prestress(exponential.lo), tie_prestress(exponential.hi));
    Q service = add(g, q(15, 2));
    TieRange h = tie_thrust("half_H_kN", service, p, chi);

    /* The quarter-span beam moments differ from their mean by opposite
       amounts. Evaluate e directly from that beam moment to avoid using
       the uncertain thrust twice. */
    Q mean = mul(q(3 * 3 * 81, 32), service);
    Q offset = mul(q(3 * 81, 64), i(15));
    Q left = add(mean, offset), right = sub(mean, offset), z = q(3 * 285, 4000);
    tie_pair("left_M_kNm", sub(left, mul(z, h.hi)), sub(left, mul(z, h.lo)));
    tie_pair("right_M_kNm", sub(right, mul(z, h.hi)), sub(right, mul(z, h.lo)));
    TieRange el = tie_pair("left_e_mm", mul(i(1000), sub(divide(left, h.hi), z)),
                           mul(i(1000), sub(divide(left, h.lo), z)));
    TieRange er = tie_pair("right_e_mm", mul(i(1000), sub(divide(right, h.hi), z)),
                           mul(i(1000), sub(divide(right, h.lo), z)));
    Q uls = add(mul(g, q(6, 5)), mul(i(15), q(8, 5)));
    TieRange full = tie_thrust("full_uls_H_kN", uls, p, chi);
    TieRange rib = tie_pair("full_uls_rib_kN", divide(full.lo, i(4)), divide(full.hi, i(4)));

    Q kern = q(115, 6);
    need(cmp(el.lo, i(0)) > 0 && cmp(er.hi, i(0)) < 0);
    field("tied_left_kern_ok", tie_gate(el.lo, el.hi, kern));
    field("tied_right_kern_ok", tie_gate(neg(er.hi), neg(er.lo), kern));
    field("tied_graded_tear_ok", tie_gate(rib.lo, rib.hi, i(720)));
}
