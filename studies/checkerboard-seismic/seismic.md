# Which seismic check governs first?

This is a sensitivity analysis of a single interior connection and one bay.
Assume the gravity connection is treated as a beamless two-way slab outside
the seismic force-resisting frame in a high seismic category. Use the larger
adjacent story drift ratio D. No analysis of a particular building establishes
the drift, seismic forces or stiffnesses below.

## 1. At 2% drift, direct shear triggers detailing

For the nonprestressed branch of
[ACI 318-19 §§18.14.5.1–3 and commentary](https://www.ocf.berkeley.edu/~chiep/wp-content/uploads/2024/01/CE-123-ACI-318-19.pdf#page=354),
let r = v_uv/(φ v_c), with v_uv denoted by `vg_MPa`. Use factored gravity
and vertical earthquake shear only. The reinforcement trigger is

    D > 1/200  and  D ≥ 7/200 − r/20.

At D = 1/50 it is active for **r ≥ 3/10**, including equality. At exactly
1/200 the low-drift exception applies. A qualifying unbonded post-tensioned
slab has a different branch. The proposed tie and collar have no demonstrated
qualification for that credit. The screen makes no finding of code compliance.
A trigger calls for detailing, including reinforcement strength, spacing,
anchorage and extension at least four slab thicknesses from the support
face. All relevant critical sections, including depth changes, need review.
Actual punching or survival cannot be inferred from this trigger.

Use the repository's SI units, g = 291/100 kPa and 15 kPa full live load.
For an illustrative positive earthquake combination take 6g/5 + q + E_v,
E_v = g/5 and zero snow. The full live factor accounts for the heavy rack load.
The assumed vertical component is a scenario input. Other combinations and
site-specific actions need separate analysis. For the square 500 mm column,
d = 335 mm, b = 500+d, b₀ = 4b, A = b₀d and A_t = 81 − (b/1000)² m².

    v_uv = 1000 A_t (6g/5 + q + E_v) / A
    λ_s² = min(1, 2/(1+d/250))
    (φ v_c)² = (3/4 × 33/100)² λ_s² × 50 = 1089/416 MPa²

The normal-weight square interior case uses the governing 0.33 coefficient
in the SI two-way concrete screen (§22.6.5.2). The aspect and perimeter
alternatives give 0.17(1+2) and 0.083(2+40d/b₀), both larger. No dowel or
clamping contribution enters this denominator. The resulting r lies strictly
between 0.846084586 and 0.846084587. It exceeds 3/5, so **any D above 1/200**
triggers detailing here. Holding the combination factors and D = 1/50 fixed,
the critical q is between 2.68915358 and 2.68915359 kPa. This is a parameter
sweep with the same full live factor throughout.

## 2. Why the peak shear check can switch independently

Model the relation between story drift and transferred joint moment by
M_sc = K D. K includes the unknown frame-to-joint rotation ratio. With square
geometry the eccentric shear fraction γ_v is 2/5. Apply the repository's
uniaxial §8.4 stress distribution in MPa, with moments in kN·m.

    J_c = d b (4b²+d²)/6
    s = γ_v 10⁶ (b/2)/J_c
    v_peak = v_uv + s |M_sc|

At 2% the example moments are 400 and 4000 kN·m. The eccentric shear
components carry 160 and 1600 kN·m, respectively. The remaining fraction
requires a flexural load path. That path and biaxial transfer remain unverified.

For comparison only, use the **experimental** active collar expression in
[`verify.py`](../../verify.py), with the proposed 3.8 MPa clamping and 480 kN
dowel terms. Treat both as hypotheses. In particular, the dowel force has
no established equivalence to a vertical prestress component.

    R = (3/4) [0.29√35 + 0.30 × 3.8 + 480000/A]
    R_cap = (3/4) [0.66√50 + 240000/A]

Even substituting 6 for √35 and 7 for √50 establishes R < R_cap. Compare
v_peak to R by moving the rational part to the left. A nonpositive difference
passes immediately, otherwise square both sides. In a separate gravity-only
6g/5 + 8q/5 check, the concentric case passes and the 546.21 kN·m rack moment
fails. The rack term uses 0.07 × (0.5 × 1.6q) × 9 × 8.5². It is excluded from
the two drift scenarios.

## 3. What the diaphragm transfers

Use a simply supported 9 m square diaphragm with uniform lateral loading,
total F = 20000 D kN. This independent force versus drift assumption gives
a common demand path for comparing modes. Reversal interchanges the chords.
At a cut x from one support, w = F/9, V = F/2 − wx, M = Fx/2 − wx²/2.
With a 9 m lever arm the chord force is M/9 and its interface shear flow
is V/9. Peak axial force and shear flow occur at different cuts.

At D = 1/50, each end collector carries 200 kN. The chord couple is ±50 kN
with peak flow 200/9 kN/m. Mean support shear on 9000 × 55 mm² is 40/99 MPa.
Assume a 250 kN collector, a 1 MPa effective shear resistance and one developed
360 mm² edge tie in tension at 195800 × 0.004 MPa. These trial properties
require testing. Compression chord stability, collectors, development, mixed
seam loading and force transfer into the lateral system remain open.

For a continuous isotropic square with four simply supported edges under
uniform shear, use the [elastic plate equation](https://vtechworks.lib.vt.edu/bitstream/handle/10919/102306/Ch11_Buckling_Columns_Plates.pdf#page=39)
and [approximate shear coefficient](https://library.ctr.utexas.edu/digitized/texasarchive/phase1/97-1f-chr.pdf#page=8).
Assume effective E = 5000 MPa and ν = 1/5 as sensitivity inputs.

    τ_cr = (5.34 + 4) π² E (55/9000)² / [12(1−ν²)]

Both verifiers enclose π between 103993/33102 and 104348/33215 before
squaring. The tests prove these bounds using eight and nine alternating
terms for each arctangent in 16 atan(1/5) − 4 atan(1/239). The plate model
assumes continuity across the seams. Local cracking, openings, free edges
and actual restraint could invalidate the elastic buckling estimate.

## 4. Bedrock of the mode order

The collector and shear limits occur at D = 1/40 and 99/2000.
Elastic buckling follows shear and precedes the tensile chord limit 8811/78125.
All these strengths scale against the same positive D. For the collar, set
M* = (R − v_uv)/s. Equality is the strength boundary D* = M*/K.

| Assumed K, kN·m per unit drift | Strict bracket on D* | First event | First strength limit |
| ---: | --- | --- | --- |
| 20000 | (0.044324165, 0.044324166) | Detailing above 0.005 | Collector at 0.025 |
| 200000 | (0.004432416, 0.004432417) | Eccentric resistance | Eccentric resistance |

Equating D* to 1/200 gives the change in event order at
**177296.663 < K < 177296.664** kN·m per unit drift. For the strength-only
comparison, equate D* to 1/40 instead. The switch lies between 35459.3326
and 35459.3328. Larger K makes the collar govern earlier. Neither switch
predicts an actual failure sequence without frame analysis and connection tests.
