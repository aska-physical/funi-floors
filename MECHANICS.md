# What the checks certify

These are elastic screening and procurement models. Neither result authorizes construction.
Inputs and exact witnesses are available through [the CLI](README.md#alternating-bays-and-fabrication).
The [original cassette](verify.py) and [half-bay study](studies/checkerboard-bracing-and-interlock-audit)
remain separate checks.

## Shared supports

[Slab](checkerboard.py) uses metres and kN. Each identical shallow bay has span $L$, rise $f$,
constant local rectangular shell depth $t$, effective bending rigidity $EI$, arch axial rigidity
$EA$ and tie rigidity $EA_t$. The program takes line loads in kN/m. A pattern bit adds the
full live load to the permanent load over that entire bay. Ends have fixed translation,
rotations are free, and adjacent bays share the horizontal translation of each interior
column with spring stiffness $c$. This idealization represents continuity through the
supports and ties only. The isolated comparison has fixed abutments, so it differs from
the freely extending tie in the original cassette calculation.

Let $B$ take successive differences of support displacements with zeros appended at both ends.
Write $d=Bx$, $k_a=EA/L$, $k_t=EA_t/L$, $k_h=15EI/(8f^2L)$ and $H_{0i}=w_iL^2/(8f)$.
The parabolic rib has bending flexibility $\int z^2 dx/EI=1/k_h$.
Check any reported thrust by substitution into

$$
d_i=(H_{0i}-H_i)/k_h-H_i/k_a,\qquad T_i=P+k_t d_i,\qquad B^\top(H-T)=c x .
$$

This gives a positive tridiagonal solve with spring coefficient $k_t+k_h/(1+k_h/k_a)$.
Common prestress $P$ cancels at interior nodes. A nonpositive tie tension or arch thrust
invalidates the model. At $r=x_{\rm local}/L$ the signed moment is
$M_i=4f r(1-r)(H_{0i}-H_i)$. The exact kern condition is $6|M_i|\le tH_i$.
The absolute maximum occurs at the crown. The certificate also records escapes at both
quarter points with zero-based bay, station, signed moment and $M_i/H_i$.

### Snap-through screen

Use the unit-crown displacement $\phi=(16/5)(r-2r^3+r^4)$ of a simply supported beam
under uniform load. For $z=4fr(1-r)$ the following integrals use derivatives in metres.

$$
a=\int z'\phi' dx=128f/(25L),\quad
g=\int (\phi')^2dx=4352/(875L),\quad
k_b=EI\int(\phi'')^2dx=6144EI/(125L^3).
$$

Here $k_b/a^2=k_h$ and $\int\phi\,dx/a=L^2/(8f)$. For downward crown increments $v$,
minimize the following tangent form over the increments $y$ of the shared translations.

$$
v^\top K v = \min_y \left[
\sum_i (k_b-gH_i)v_i^2+k_a\|av-By\|^2+k_t\|By\|^2+c\|y\|^2
\right].
$$

The minimizing $y$ solves $[(k_a+k_t)B^\top B+cI]y=k_a a B^\top v$.
Eliminating this positive block preserves all negative and zero modes.
Rational symmetric elimination carries the basis through every congruence.
With a zero diagonal and nonzero cross term, adding or subtracting the partner vector
gives a nonzero pivot. A zero row yields a null vector. Inertia is ordered
$(n_+,n_0,n_-)$. Only positive definiteness passes. Multiply the returned matrix
by the witness to check $Kv=0$ for a neutral mode or $v^\top Kv<0$ for instability.

For the README slab, pattern 1010 has inertia $(3,0,1)$ and positive diagonals.
The short witness $(1,-2,2,-1)$ gives $-12920477999104/464080276125$ in the quadratic form.
Both three-bay phases pass. The [reverse regression](tests/test_checkerboard.py) has
a kern escape only under 010. Check both phases even on an odd chain.

This is a frozen-geometry initial-stress test on a restricted displacement space.
The all-loaded four-bay chain also admits the negative direction in the example.
The comparison is with the isolated bay. An actual limit point, bifurcation type,
post-buckling path or dynamic collapse would require nonlinear equilibrium analysis.
For background on restraint sensitivity and second variations see
[Gu, 2013](https://d-scholarship.pitt.edu/concern/etds/d8b98382-351b-429e-81e3-9506d3e6074c)
and [Pi, Bradford and Tin-Loi, 2007](https://doi.org/10.1016/j.ijsolstr.2006.07.011).

## What an invariant order covers

[Fabrication](fabrication.py) prices a separate 3 m wide steel-tie option and the
innermost ring of U-stirrups around a square 500 mm column. The default live load is
15,000 Pa. Shell thickness $t$ in mm gives dead load $1910+24(t-55)$ Pa plus 1,000 Pa
superimposed. With $q=1.2D+1.6L_{\rm live}$ in N/mm² and span $L$ in mm,
tie demand is $3000qL^2/(8\cdot285)$ N. Use the first of 22, 25 and 32 mm bars
(380, 490 and 804 mm²) fitting twelve sockets at 400 MPa. These are illustrative
catalogue assumptions. The arch and purchasing models use separate load cases.

Take $d=280+t$, $b=500+d$. Use the patterned moment of ACI 318-14 §8.10.7.2 and
the square-column shear transfer from ACI 318-19 §8.4.4.2.3 as in [verify.py](verify.py).
With $M=0.056L_{\rm live}L(L-500)^2$ in N mm using live pressure in N/mm²,

$$
v=q(L^2-b^2)/(4bd)+6M/[5d(4b^2+d^2)] .
$$

For normal-weight C50 with no collar credit take $S=\sqrt{25000/(250+d)}$ and
$\varphi=0.75$. Use zero rails if $v\le U=\varphi\,0.33S$. Otherwise choose the least
positive multiple of four $n$ with $v\le R_n=\varphi(0.17S+n\,2\cdot78\cdot400/(4bs))$
at radial pitch $s$. Reject stress above $\varphi\,0.5\sqrt{50}$, unavailable ties
and invalid dimensions anywhere in the box. Radical comparisons square only nonnegative
quantities. Each rail costs one D10 two-leg blank of length $2d+330$ mm.
This uses the inner-section equations in [ACI 318-19 §§22.6.5–7](https://www.ocf.berkeley.edu/~chiep/wp-content/uploads/2024/01/CE-123-ACI-318-19.pdf#page=420).
Outer sections, further rings, anchorage and complete reinforcement detailing need separate design.

### Why four corners suffice

The tie diameter and count increase lexicographically with span and thickness.
Rail count increases with span and pitch. It decreases weakly with thickness even
including self-weight, as follows. Set $F=bv$. For $d_2>d_1$, the moment term in
$dF$ decreases and the gravity term increases by at most $C(d_2-d_1)$ with
$C=0.0000288L^2/4\le1036.8$ N/mm. Therefore

$$
F_2\le(d_1/d_2)F_1+(1-d_1/d_2)C .
$$

Over the catalogue $310\le d\le400$ and $bU>C$. If the deeper section needs rails,
$F_2>C$ implies $F_1>F_2$. Both $bU$ and $bR_n$ increase with depth, so the shallower
section needs at least as many rails. The same argument covers the stress cap.

Compare the all-low and all-high corners and each with its shell thickness exchanged.
Equal SKUs at these extrema fix piece counts. Increasing lengths or kerf can only remove
feasible assignments. Equal optimal packs at both ends then fix the purchase throughout
the box. This argument covers continuous perturbations between the integer bounds before
any shop rounding. For a hold, bisect a path between differing orders until two settings
differ by one millimetre on one axis, the smallest possible change on the shop grid.
Continuous threshold crossings have no positive minimum separation.

## Cutting stock and reproduction

For one grade and diameter at a time, the Kantorovich assignment puts each requested
piece on exactly one purchased bar. A bar with $m$ cuts must fit their lengths plus
$(m-1)$ kerfs, with no end trim. The [Python](stock.py) and [C11](stock.c) solvers
try each feasible multiset containing the longest outstanding cut and reuse the
optimal solution for the remainder. Any packing can place such a bar first.
Minimize cost, then purchased length, then bar count. The latter two fix the counts
of 6 m and 12 m bars. Prefer more of the longest differing cut to break plan ties.
The two prices in cents are 600 and 1100 for stirrups, and 6 and 11 times nominal
area in mm² for ties. Prices exclude labour, concrete, offcut credit and taxes.

Use at most 128 pieces, lengths 1–12,000 mm, kerf 0–12,000 mm and positive prices
up to one billion cents. The product of one plus each cut multiplicity may not exceed
8,192. Larger orders raise an error. Build a trusted library for the CLI's
`--library` option and run both benchmarks with

```bash
cc -std=c11 -O3 -Wall -Wextra -Werror -fPIC -shared stock.c -o stock.so
python3 -I -B benchmark.py ./stock.so
```

[The slab sweep](benchmark.py) includes the explicit four-bay witness and 499 seeded draws.
It times the seven exact cases together, then independently integrates the shape by Gauss
quadrature, solves for displacements and counts eigenvalue signs of the full matrix
including the positive support block. Numerically unresolved boundaries abort the sweep.
[The order sweep](benchmark_orders.py) exhausts integer settings with separate integer
threshold and pack calculations. It repeats each order varying kerf alone. Two fifths
of orders target near fits. Throughput times 500 mixed seven-cut reinforcement kits
including Python call overhead, excluding compilation and the independent partition search.
The [pinned results](results/sweeps.json) exclude machine-dependent timings.
