# A vault that passes all 128 corners and loses full compression between them

At 8 mm of horizontal spread the nominal rib passes. At 10 mm the thrust
line leaves the middle third by **1/300 mm**, between the stations on a
16-point grid. The same change in the support reaction height also takes
the two-mode rib past its first limit point. Reducing the rib spacing from 875
to 600 mm removes the instability while preserving the kern escape.

This study extends the questions in the [half-span calculation](../checkerboard-bracing-and-interlock-audit/)
and the [initial stiffness check](../../MECHANICS.md). It certifies two
reduced rational models on synthetic seven-input tolerance boxes. A 2D
arch with vertical joints and a two-mode rib of a 3D vault share the
inputs below. Each makes its own kinematic assumptions.
There is no building-code approval, physical test or full 3D nonlinear
finite-element shell validation here.

## The missed case

Lengths are in mm, forces in N, and stresses in MPa. A row is one independent
continuous interval. Every entry in the last column is strictly interior.

| Input | Closed interval | Witness |
| --- | --- | ---: |
| Final pin spacing $L$ | [9030, 9050] | 9040 |
| Crown rise $f$ | [317.45, 317.55] | 317.5 |
| Vertical rib thickness $t$ | [61.22, 61.24] | 61.23 |
| Half-span pressure imbalance $\eta$ | [0.11199, 0.11201] | 0.112 |
| Horizontal spread $\delta$ | [2, 14] | 10 |
| Joint friction $\mu$ | [0.24, 0.26] | 0.25 |
| Compressive capacity $f_c$ | [29, 31] | 30 |

The counterexample depends on a **profiled bearing**. Prescribe the height
of both support pins above the springing centreline by the parabolic seat
$b=\delta(20-\delta)/20$. The variable $\delta$ measures travel from a
reference setting. $L$ already includes that travel. Measuring them
independently allows the reference span to vary. This is a synthetic
boundary condition, with no assumption that an ordinary bearing follows it.
The two endpoints give $b=1.8,4.2$ and the midpoint gives $4.8$. The
interior maximum is $5$ at $\delta=10$.

At the witness on the heavier half, put $u=2x/L$. The signed kern clearance is

$$
t/6-e(u)=30(u-5/12)^2-1/300.
$$

At $x/L=5/24$ the eccentricity is $245/24$ mm. [The controls](controls.py)
check the **whole span at every corner** and, separately, the **whole box
at every grid point**. The minimum grid clearances in mm are

| Stations as fractions of span | Clearance |
| --- | ---: |
| $j/15$ for $j=0,\ldots,15$ | $92941/75000000$ |
| $(2j+1)/32$ for $j=0,\ldots,15$ | $9021761/1536000000$ |
| $j/16$ for $j=0,\ldots,16$ | $3458941/76800000$ |

Sliding and the linear crushing check pass throughout this box. A kern escape invalidates
the full-contact stress assumption. It does not establish a collapse
mechanism. See [Block, Fig. 2.4](https://web.mit.edu/masonry/papers/block_SMArchS_2005.pdf#page=14)
for the distinction between first tension and hinge formation.

The stability test is global and independent of station selection.
At 875 mm spacing the witness load $584361741824/1494873046875$ exceeds
even the perfect rib's first loss at $25/64$. At 600 mm it falls to
$667841990656/2491455078125$. The [two-mode calculation](MODES.md)
isolates the first loss at the witness imperfection between
$39056080485489475909673/10^{23}$ and $39056080485489475911673/10^{23}$.
The symmetric path alone continues up to $1/2$ at zero imperfection.
The [certificate](certificate.json) includes both folds and two pairs of
loads where binary64 rounding hides the change from five equilibria to three.

## From equilibrium to a closed-box test

Take a 300 mm wide unreinforced strip at pitch $s$. The mean pressure is
fixed at 8 kPa including all gravity loads, so $w=s/125$ N/mm. Apply
$w(1+\eta)$ on the left half and $w(1-\eta)$ on the right.
The rib centreline is $4fr(1-r)$ at $r=x/L$. A third pin at the crown
fixes the thrust by moment equilibrium about that pin. Write $g=f-b$.
The vertical reactions and thrust are

$$
R_{l,r}=wL(2\pm\eta)/4,\qquad H=wL^2/(8g).
$$

With $u=2\min(r,1-r)$ and $A=\eta g$, subtract the centreline from
$b+M_{\rm beam}/H$. This gives the vertical eccentricities

$$
e_{l,r}=b(1-u)^2\pm A u(1-u).
$$

On each vertical cut require $6|e|\le t$, $|V|/H\le\mu$ and
$H(1+6|e|/t)/(300t)\le f_c$. The last expression is the extreme fibre
stress for linear full contact. Beyond first tension it is only a formal
screen. Local pin stresses, cracking, joint redistribution, transverse
action and post-limit dynamics are outside these equations.

[The enclosure](vault.py) uses attained extrema. Write subscripts $-$
and $+$ for interval endpoints. Evaluate $b_-$ at the lower of the two
endpoint heights and $b_+$ at the spread closest to 10.

* The left ordinate dominates both absolute values. On $[1/2,1]$ it
  decreases. On $[0,1/2]$ its derivative in $b$ is
  $(1-u)(1-u-\eta u)\ge0$. Thus the largest eccentricity occurs at
  $f_+,b_+,\eta_+$. For fixed parameters its maximum $E$ is $b$ when
  $A\le2b$, otherwise $A^2/[4(A-b)]$ by completing the square. Compare
  with $t_-/6$. On a fixed grid the expression is affine in $b$, so
  both height extremes suffice even past $u=1/2$.
* Shear decreases along the span, with greatest magnitude at the left
  support. Compare $(4+2\eta_+)(f_+-b_-)/L_-$ with $\mu_-$.
* Crushing uses **minimum rise**. At each $u$, the stress factor
  $(1+6e_l/t)/g$ equals
  $(1+6b(1-u)^2/t)/(f-b)+6\eta u(1-u)/t$.
  This gives $L_+,f_-,b_+,t_-,\eta_+,f_{c-}$ for the comparison.
* Use $EA=10000\cdot300t$ N and $P=3wL^4/(64EA g^3)$ for the modal test.
  The maximum $P$ uses $L_+,f_-,b_+,t_-$. The prescribed residual
  force $\epsilon=\eta/125000$ is a separate synthetic load scaling.
  The first critical load decreases with $\epsilon$, so use $\eta_+$
  simultaneously and reject equality. [The derivation](MODES.md) includes
  the full branch count, Morse indices and exact Krawczyk inclusions.

### Crossing, tangency or positive clearance

For every distinct thickness and rise, [the polynomial replay](algebra.py)
tests the critical half at both nominal and worst inputs. The quadratic

$$
p(u)=t/6-b+(2b-A)u+(A-b)u^2
$$

has positive endpoints in this catalogue. The [Sturm sequence](https://math.berkeley.edu/~bernd/cbms.pdf#page=11)
counts distinct interior roots. The [Hermite signature](https://rtca2023.github.io/pages_Paris/files_m5/rag-ihp.pdf#page=3)
counts all distinct real roots. For real crossings the [Schur–Cohn test](https://www.sciencedirect.com/science/article/pii/S0747717198902206)
also puts both roots of $p((z+1)/2)$ inside the open unit disk. The recursion
requires $|a_0|<|a_n|$, subtracts $a_0/a_n$ times the reversed polynomial
and divides by $z$. A complex pair can pass the disk test too, which is
why the real counts matter.

Of 1,118 worst-case quadratics, 672 stay positive, one touches and 445
cross twice. The tangency at $t=56,f=240$ fails the modal check even
at the smallest pitch. At the witness geometry, thicknesses $245/4\pm2^{-49}$
both round to $245/4$ in binary64, with spacing $2^{-47}$. One has two
crossings and the other has none. Treating the rounded tangency as a pass
would release the thinner case. All rounding probes use rational distances.

## How much material buys less thrust?

Sweep $t=50,52,\ldots,100$, $f=210,215,\ldots,420$ at 9000 mm nominal span
and pitches $s=400,425,\ldots,900$. Use $L\pm20$, $f\pm5$, $t\pm2$,
$\eta\in[0.075,0.125]$, $\delta\in[2,14]$, $\mu\in[0.17,0.23]$ and
$f_c\in[15,21]$. Nominal means the midpoint of every input interval.

**12,906 of 23,478** pass at nominal inputs. **5,022** pass their entire
boxes and **36** are nondominated. Even the smallest passing kern clearance
is positive at $1/544$ mm. Minimise nominal material volume per plan area
$24+300(t-24)/s$ mm, counting 24 mm infill between the strips, and maximum
horizontal reaction **per rib** $wL_+^2/[8(f_--b_+)]$. Infill contributes
no axial stiffness here. The competing objectives give these two ends of
[the full front](certificate.json).

| $t,f,s$ in mm | Material in mm | Maximum thrust in N |
| --- | ---: | ---: |
| 84, 355, 825 | $504/11$ | $4474822/23$ |
| 78, 355, 400 | $129/2$ | $6508832/69$ |

[Python](replay.py) scans increasing material and retains new thrust minima,
including identical objective pairs. [C11](sweep.c) inserts each passing
design into the current front and removes dominated members. Dominance
requires weak improvement in both objectives and strict improvement in one.

## Replay from the repository root

```sh
sh studies/exact-box-vault-envelope/check.sh
```

Use Python 3.12 or newer and GCC on Linux. No Python packages are required.
Three isolated Python runs reproduce the pinned certificate. The replay
compares fold brackets, controls, all pairs of nominal and box failure masks,
counts and reduced Pareto fractions byte for byte with both C builds.
Mask bits 1, 2, 4 and 8 denote kern, friction, compression and first loss.
Run `python3 -I -B studies/exact-box-vault-envelope/replay.py --rows NEW_FILE`
to keep the row stream. The JSON goes to standard output.

C accepts only the built-in catalogue and controls. Rational comparisons
use continued fractions. With rise in twentieths, depth in hundredths
and imbalance in hundred-thousandths, scaled $A$ is at most 106250000.
Thus $6A^2<7\cdot10^{16}$. The scaled modal denominator is at most
$10000\cdot8500^3$, the numerator at most $900\cdot905^4$, and the
stress products stay below $2\cdot10^{14}$. These fit unsigned 64-bit
integers. C stops on a load unresolved by the verified rational brackets.

Each timed run evaluates all four box conditions 128 times over the
catalogue on one thread. The one million boxes/s floor applies separately
to the optimised and sanitised runs. It excludes compilation, root
isolation, nominal checks, Pareto filtering and output. Timings are
machine dependent and excluded from the certificate.
