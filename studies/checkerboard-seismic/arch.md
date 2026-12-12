# Why the half-span load governs

## 1. The observed switch

Use a 9 m span L, 3 m width B and rise f = 285/1000 m. For comparison with
[#7](https://github.com/aska-physical/funi-floors/issues/7), set permanent
pressure g = 291/100 kPa and live pressure q = 15 kPa. The centerline is
z = 4fx(L−x)/L². The baseline has simple end hinges and a **crown hinge**.
The separate [elastic tie calculation](connections.md#compatible-tie-sensitivity)
uses the mass-derived permanent load and allows a residual crown moment.

Equal live loads give M = 0 everywhere in the hinge model. Putting q on the
left half only gives H = 84321/76 kN and M = ±3645/64 kN·m at the two quarter
points. The signed vertical offset e = M/H of the thrust line on a vertical
cut is ±285/5552 m. At the positive peak e/h is 7125/7634 for a 55 mm shell
and 7125/15962 for a 115 mm rib. Both exceed 1/6. The shell exceeds 1/2 as well.
These vertical cuts use H as the normal force. A section perpendicular to
the curved rib would require a different force projection.

## 2. Why uniform load conceals bending

Put a = B(g + q_left), b = B(g + q_right) in kN/m. Vertical and moment
balance give R_A = L(3a+b)/8 and R_B = L(a+3b)/8. With positive-part brackets,

    M_beam(x) = R_A x − a x²/2 + (a−b) [x−L/2]₊²/2
    H = M_beam(L/2)/f = (a+b)L²/(16f)
    M(x) = M_beam(x) − H z(x)
    e(x) = M(x)/H

The parabola cancels the mean load exactly. Let u = min(x,L−x).
The remainder is (a−b)u(L−2u)/8 on the left and its negative on the right.
It vanishes at all three hinges. Completing the square gives the global
extrema at u = L/4, independent of any sampling grid. For q/0 define r = q/g.

    V₀ = BqL/8 = (R_A − R_B)/2
    |M|max = V₀ L/8
    V₀/H = 2(f/L)/(1 + 2g/q)       for q > 0
    |e|max/h = (f/h) r/[4(2+r)]

V₀ is the reference imbalance in the earlier audit. Statics alone does
not specify how much of it a particular seam attracts.

## 3. Why the section loses compression

On a gross uncracked section with longitudinal strain linear in depth,
the least normal compression is H/A − |M|c/I. The limiting vertical offset is
k = I/(Ac), or h/6 for a rectangle. The positive and negative quarters unload
opposite fibers. For the local T, combine a 3000 × 55 mm flange with four
65 × 60 mm webs. From the flange top the centroid is 19545/602 mm.
A = 180600 mm² and I = 28112211250/301 mm⁴. Take c = 115 − centroid at
the bottom and c = centroid at the top.

For k < f/4 the derivative of |e|max with r is positive and inversion gives
**r_crit = 8k/(f−4k)**. Equality is zero stress at one fiber. For k ≥ f/4
there is no finite crossing. For a fixed k below the peak, exceedance is
the open interval |u−L/4|² < (L/4)²(1−k/|e|max). The certificate bounds
the first u to 1/10⁶ mm and reports the squared radius. The top-fiber
interval is measured from the right end. These intervals hold the trial
section constant along the span. A varying haunch requires its own k(x).

| Limit | Critical q/g | First failing integer q in kPa |
| --- | ---: | ---: |
| T bottom | 89959076/466487789 | 1 |
| Shell kern | 44/149 | 1 |
| T top | 89959076/156220601 | 2 |
| Rib kern | 92/125 | 3 |
| Shell outer face | 44/35 | 4 |
| T compression screen | 190083527588/97155622629 | 6 |
| Rib outer face | 92/11 | 25 |

The compression screen uses the repository's 0.45 × 50 MPa service limit.
With C = BL²/(8f), H = C(g+q/2), its peak gross-section compression in MPa is
1000H/A + 10⁶BqL²/(64Ak_bottom) using m for L, f and mm for the section.
This affine function gives the stated crossing. The uncracked stress beyond
tension onset is diagnostic only. No cracked flexural resistance, stability
or snap-through load follows from this calculation.

## 4. Why key force depends on compatibility

Model opposite panels with a uniform vertical transfer p kN/m along their
longitudinal seam on one half, reversed on the other. Assume equal end
restraints. The half-span resultant P = pL/2 reduces the line-load contrast
by 2p, preserves the mean and reduces peak bending by PL/16 up to full
equalization. For a pair with identical linear response and zero relative slip
the effective loads coincide, so p = Bq/2. Half that transfer gives P = V₀.
For three panels loaded left/right/left, equalization requires Bq−p = 2p.
The two outer panels each unload into the middle one. Every panel sees 10/5 kPa,
leaving |e|max = 11875/694 mm, outside both T kern limits.

Assume a trial 400 mm key with shear area 55 × 400 mm² at 2 MPa and projected
bearing area 25 × 400 mm² at 5 MPa. The lower resistance is 44 kN in shear
versus 50 kN in bearing. These are assumed effective strengths. Counts per
seam per half assume equal sharing of the distributed resultant. ULS applies
8/5 to live contrast and common dead load cancels.

| Transfer | P at 15 kPa, kN | Single-key critical q/g | First integer q | Keys, service / ULS |
| --- | ---: | ---: | ---: | ---: |
| Pair, half equalization | 405/8 | 35200/7857 | 14 | 2 / 2 |
| Pair, full equalization | 405/4 | 17600/7857 | 7 | 3 / 4 |
| Three, full equalization | 135/2 | 8800/2619 | 10 | 2 / 3 |

## 5. Joint equilibrium and kinematic limit

At fixed q the smallest uniform pair transfer keeping both extreme fibers
nonnegative is obtained by setting the residual moment equal to H k_bottom.
In consistent units,

    P_min = max(0, BL[q − (4k_bottom/f)(2g+q)]/4)
    q_crit = [4 P_cap f/(BL) + 8 k_bottom g]/(f−4 k_bottom)

For one 44 kN key per half, q_crit/g = 1078737046148/407243839797.
At 8 kPa the seam cannot both carry the required force and keep the pair
in the kern. The uniform case has zero transfer and zero bending. On the
nonnegative whole-kPa grid at this fixed g every first failure above equals
floor(q_crit)+1 by monotonicity. For example 14/0 is the first simultaneous
failure of the isolated shell, service compression and reference key screens
while 14/14 passes those screens. These are separate load-sharing hypotheses.
A real distribution needs slip stiffness, key spacing, end restraint, cracking
and test data. Discrete point forces can change the bending diagram.
