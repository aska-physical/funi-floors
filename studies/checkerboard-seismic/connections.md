# Web openings and carbon load transfer

These conditional calculations use the dimensions and resistance expressions in
[`verify.py`](../../verify.py) with the [checkerboard study](../checkerboard-bracing-and-interlock-audit/)'s
permanent load of 291/100 kPa. A gate of 1 includes equality. No coupon, component or
assembly capacity has been measured here.

## Shear through a web opening

Use the repository's **beam cut** at quarter span. Let D = (6/5) × 3 × 291/100 and
Q = (8/5) × 3 × 15 in kN/m. Under full load, V = (D + Q)L/4 = 185571/1000 kN.
For left-half live load the left reaction is DL/2 + 3QL/8. Subtracting the load
through L/4 gives DL/4 + QL/8 = 104571/1000 kN. The right quarter has opposite
shear. The residual shear after removing the funicular mean peaks at QL/8 = 81 kN
at the hinges. The full-load quarter cut governs these three demands.

Assume two equally engaged 45° legs in each of four ribs, with adequate development
and the same resistance in either loading direction. Vertical equilibrium gives
8N/√2 = V without concrete credit, so N² = V²/32. Each 65 mm² leg has assumed
design resistance (3/4) × 65 × 195800 × (4/1000) / 1000 = 38181/1000 kN.
In the repository's additive model both contributions share √2, since √50 = 5√2.
For leg area A in mm² the exact capacity test is

    C = (3/4) × 4 × (2 × 65 × 48) × (17/100) × 5 / 1000
    F(A) = (3/4) × A × 195800 × (4/1000) / 1000
    V² ≤ 2[C + 4F(A)]²

Both sides before squaring are nonnegative. The leg demand lies strictly
between 32.804 and 32.805 kN. Capacity without the diagonals lies between
22.502 and 22.503 kN and fails. With diagonals it lies between 238.487
and 238.488 kN.
The first passing whole area is 50 mm² per leg (49 fails), or 56 mm² (55 fails)
if C = 0. Loss of a load path invalidates the equal sharing assumption.

**Placement remains unresolved.** A 200 mm duct plus two 48 mm ligaments needs
296 mm below the shell, exceeding the 115 − 55 = 60 mm local web. The 380 mm
corner has nominal depth for it, but the quarter-span demand cannot be carried
over to the corner. Moving the duct needs a fresh cut, clearance and connection
checks. Even full-load beam shear doubles from quarter span to support.

## Rib end and pocket

Assume the entire horizontal thrust divides equally among four ends at each support.
Compare the nominal 700 kN in [#3](https://github.com/aska-physical/funi-floors/issues/3),
the upstream rounded tie result 2856.82/4 = 142841/200 kN as a sensitivity input,
and the crown-hinge full-load bound W = (D + Q)L²/(8f × 4) = 556713/760 kN.
This last value is the largest in the prescribed load set. The 480 kN collar
dowel is a separate detail and falls 220 kN short even at nominal load.

For illustration, require a **series** pocket interface to develop the full W.
Assume two 115 mm high faces along a 400 mm sleeve at the deeper end. Average
bond demand is 1000W/(2 × 115 × 400) = 556713/69920 MPa. Trial uniform shear
of 8 MPa would give 736 kN. This input and the following capacities are untested
hypotheses. They give required test targets, with no extra credit for friction.

* In the draft single-pin arrangement, assume the sleeve transfers W through the
  45° pin alone. Its axial pull and transverse shear each have square W²/2.
  Check each against 260² kN² and transverse bearing on a projected 40 × 65 mm²
  area against 100² MPa². The component demand is between 517.967 and
  517.968 kN. The corresponding bearing stress is between 199.218 and
  199.219 MPa. The single-pin resultant limit is between 367.695 and
  367.696 kN. All three checks fail individually. Interaction and failure
  ductility need testing.
* As separate [#7](https://github.com/aska-physical/funi-floors/issues/7) alternatives,
  use longitudinal shear connectors, each limited to 260 kN and to 100 MPa
  bearing over the same projected area. For equal axial stiffness of the two
  adherends, let T be cumulative transferred force. Adjacent pin forces differ
  by the relative extension times connector stiffness. With λᵢ = 4 × interval
  length / sleeve length, the discrete Volkersen equations are

      T₀ = 0, Tₙ = W
      Pᵢ = Tᵢ − Tᵢ₋₁
      Pᵢ₊₁ − Pᵢ = λᵢ (2Tᵢ − W)

  The positive couplings give strict diagonal dominance for the interior T.
  The Python solver varies the first pin force to close the end condition.
  The peak share s = max(Pᵢ)/W is load independent, so each row passes exactly
  up to min(260/s, 1200 × (1 − 40n/400), 736) kN. The second term is the
  earlier study's linear ligament proxy, with n holes. More holes lower that
  bound even when they relieve the lead pin.

| Layout and interval weights | Peak at 700 kN | Limiting load per rib | First limit |
| --- | ---: | ---: | --- |
| Four equal (1,1,1) | 275 kN | 7280/11 kN | Pin shear and bearing |
| Four graded (1,4,1) | 245 kN | 720 kN | Ligament |
| Six equal | 73150/299 kN | 480 kN | Ligament |

Only the graded alternative passes the nominal and upstream reported demands.
**All three fail the rigid full-load case.** The interval weights describe the
transfer model alone and leave edge distances unresolved. Anchor pulls and
observed gradual failure must precede selection of sleeve length, wedge angle
or pin details. Bond distribution, confinement, splitting, web stability,
cyclic reversal and protection during fire remain open.

## Compatible tie sensitivity

The `tied_` block independently encloses the equations of [`verify.py`](../../verify.py).
Its geometry gives mass 4878/25 kg/m² and permanent load
g = 1 + mass × 9.80665/1000 = 728368387/250000000 kPa.
All interval endpoints round outwards on a 1/10⁹ grid in their named units.

1. For x = 2(175 − 50)/58 = 125/29, multiply each preceding positive series term by
   x/n and round down and up through n = 24. The remaining sum lies between zero
   and the upper 24th term times (x/25)/(1 − x/26), since later ratios are at most
   x/26. The recovery force P = (4 × 980 × 435 / 1000)(exp(x) − 1)/(exp(x) + 1)
   increases with exp(x).
2. Enclose √50 using consecutive integer ticks and squares. Use the repository's
   arch stiffness proxy I = (4 × 65 × 115³ + 3000 × 55³)/12 in mm⁴ and
   EA = 4(360 × 195800 + 980 × 165000) in N. Set χ = 15 × 4700√50 I/(8 × 285² EA).
   Equality of arch shortening and tie elongation gives H = (Hᵣ + χP)/(1 + χ)
   for rigid reference thrust Hᵣ. The slope in χ has the sign of P − Hᵣ and
   the slope in P is positive. Thus the corners enclose both load cases.
3. With live load q = 15 kPa on the left half only, quarter-span beam moments
   are 3L²(3g/32 + q/16) on the left and 3L²(3g/32 + q/32) on the right.
   For either beam value B, use M = B − 3fH/4 and signed e = B/H − 3f/4.
   Both decrease with H. The magnitudes differ because the tie permits a
   nonzero crown moment.

The signed offsets lie in [43.907308762, 43.907308874] and
[−55.855666631, −55.855666562] mm respectively. Both exceed the 115/6 mm
local kern in magnitude. Under full factored loading (6g + 8q)/5 the
compatible H/4 lies in [714.204178268, 714.204178552] kN. This is below
the 720 kN graded tear proxy. A change in restraint can reverse that result.
Recovery stress, slip, actual hinge behavior and the section stiffness after
cracking still require physical evidence.
