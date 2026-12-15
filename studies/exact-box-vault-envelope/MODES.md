# Which equilibrium disappears first?

Constraining this rib to stay symmetric gives a snap-through load of $1/2$.
Allowing one antisymmetric displacement exposes a loss of stability at $25/64$,
while the symmetric tangent is still positive. A residual antisymmetric force of
$10^{-6}$ moves that first loss below $390555930/10^9$ and changes a pitchfork
into a fold. These are dimensionless static thresholds.

[Wiebe and Virgin, §3(a)](https://pmc.ncbi.nlm.nih.gov/articles/PMC4950210/) discuss
how an asymmetric instability can precede the symmetric limit in a buckled
beam. The shape functions, spring constants and loads below are illustrative
choices for this rib.

## Reduction

Use $u$ for fractional span, $g$ for the effective rise, $w$ for the mean line
load and $EA$ for the rib axial rigidity in consistent units. Take
$\phi(u)=4u(1-u)$ and let $\psi$ equal $\phi(2u)/2$ on the left half and
$-\phi(2-2u)/2$ on the right. Their derivatives are orthogonal on the unit
interval and each integrates to $16/3$ when squared. Write the deformed ordinate as
$g[x\phi-y\psi]$ relative to the support reaction line, with $x=1-q$ and
$q$ the downward crown displacement in units of rise. The two displacement
coordinates are $(q,y)$. The shallow slope approximation gives a length increment
$\Delta=8g^2(x^2+y^2-1)/(3L)$ relative to the initial parabola.

Divide the stretching energy $EA\Delta^2/(2L)$ and the work $2wLgq/3$ by
$128EA g^4/(9L^3)$. Add prescribed modal springs and a small residual load
$\epsilon=\eta/125000$ on the antisymmetric mode. This last scaling is a
synthetic imperfection study. Direct projection of a half-span pressure
difference would give a different force. The [catalogue](README.md) uses

$$
U=\frac{(x^2+y^2-1)^2}{4}+\frac{q^2}{8}+\frac{7y^2}{32}-Pq-\epsilon y,
\qquad P=\frac{3wL^4}{64 EA g^3}.
$$

With $A=3/4$, $B=9/16$, $D=A-B$, $s=x^2+y^2-B$, stationarity and its Hessian
in $(x,y)$ are

$$
x(s-D)+P-1/4=0,\qquad sy=\epsilon,\qquad
K=\begin{pmatrix}s-D+2x^2&2xy\\2xy&s+2y^2\end{pmatrix}.
$$

## All branches

At zero imperfection either $y=0$ and $P=1/4+x(A-x^2)$, or $s=0$ and
$P=1/4+Dx$. On the axis the two stiffnesses are $3x^2-A$ and $x^2-B$.
The Morse index (number of negative stiffnesses) is therefore 0, 1, 2
as $|x|$ decreases through $3/4$ and $1/2$. At the two thresholds respectively
there are 0 and 1 negative directions, each with one null direction. Off the
axis $\det K=-2Dy^2<0$ so both branches have index 1. They meet the loaded
positive-$x$ axis from below the bifurcation load, a subcritical pitchfork.
The later axial fold has nonzero curvature $-6x$.

For $0<\epsilon\le10^{-6}$ take **both** signs of $x$ wherever

$$
y=\epsilon/s,\qquad x^2=s+B-y^2\ge0,\qquad P=1/4+x(D-s).
$$

Every finite equilibrium occurs here. The only singularities satisfy

$$
F(s)=s^2\det K=s^3(3s+2B-D)-2D\epsilon^2=0.
$$

The derivative $3s^2(4s+2B-D)$ and endpoint signs give exactly two real
roots $s_-\in(-1/3,-5/16)$ and $s_+\in(0,1/10000)$. At either root
$x^2=(D-s)(3+8s)>0$, and $dP/ds=-F(s)/(2xs^3)$ has a simple zero. Thus all
four events are folds. Negative $x$ reflects each load to $1/2-P$.
The index is 2 below $s_-$, 1 between the roots and 0 above $s_+$.
Indeed $(-y,x)$ has negative quadratic form for $s<0$, while $K_{22}>0$
for $s>0$. At $s_-$ and $s_+$ one direction is neutral and the other is
negative and positive respectively.

Starting from $P=0$ on the positive-$x$ minimum, $s$ decreases from above
$D$ to $s_+$. Increasing $\epsilon$ raises $s_+$, which strictly decreases
both $D-s_+$ and $x^2=B-3s_+/2-8s_+^2$. Thus the first limit decreases
continuously from $25/64$. This makes the upper imperfection endpoint the
governing one for the whole interval. At $s_-$ the saddle and maximum meet,
continuing the symmetric limit point away from perfect loading.

## Exact isolation and a binary64 counterexample

[The replay](modes.py) bisects $F$ to seed rational centres, then checks the
three equations consisting of stationarity and $\det K=0$. At the perfect
pitchfork the augmented system is singular. There the replay uses the first
equation, $y=0$ and $K_{22}=0$, justified by the exact branch factorisation.
For either system $G$, take $C=G'(z)^{-1}$ at the rational centre and an
infinity-norm box of radius $R=10^{-20}$ around $z=(x,y,P)$. Inside
$|x|,|y|<1$ the determinant has pure second derivatives bounded by 48 and
mixed derivative $24xy$. Each row of $G'$ varies by at most $144R$ in
absolute row sum. The replay checks every row $i$ of the
[Krawczyk inclusion](https://ww2.ii.uj.edu.pl/~zgliczyn/cap07/krawczyk.pdf#page=3)

$$
|(CG(z))_i|+144R^2\sum_j|C_{ij}|<R.
$$

This bounds the image of $v\mapsto v-CG(v)$ strictly inside the box and
its derivative norm below one, proving existence and uniqueness. For
$\epsilon=10^{-6}$ the positive-$x$ fold intervals, in units of $10^{-24}$,
are

| Event | Lower load | Upper load |
| --- | ---: | ---: |
| First loss | 390555929160257970156732 | 390555929160257970176732 |
| Continuation of symmetric limit | 499999999994879999989972 | 499999999994880000009972 |

As an independent check, at regular probes with $P\ne1/4$ the real roots of

$$
(s-D)^2(s^3+B s^2-\epsilon^2)-(P-1/4)^2s^2
$$

correspond one-to-one to imperfect equilibria since $s\ne0,D$. Sturm counts
split at the two fold enclosures give the indices, with Hermite signature
checking the total. For the perfect rib use the axial cubic and add the
off-axis pair when $(P-1/4)^2<BD^2$. In order of increasing load the five
open regions between and beyond the four critical loads give counts by
index $(1,0,0)$, $(1,1,1)$, $(2,2,1)$, $(1,1,1)$, $(1,0,0)$ in each case.
No root can escape to infinity at bounded load because the leading radial
term of the gradient is cubic. The counts therefore persist between events.

The same quintic resolves loads inside a coarse threshold bracket. For
$P>1/4$ the interval $0<s<D$ selects positive $x$. Its feasible part starts
at $x=0$ since $s+B-\epsilon^2/s^2$ increases strictly there. The load
starts at $1/4$, reaches its unique maximum at $s_+$ and returns to $1/4$
at $D$. Two distinct roots in this interval certify the minimum still
exists, one is the fold, and zero means the branch has disappeared.

The two endpoints of the first interval round to the same binary64 number,
$7035630148133903/2^{54}$. Yet five equilibria exist at the lower load and
only three at the upper. The perfect pair $25/64\pm2^{-57}$ likewise
rounds to $25/64$. Both checks use exact distances to the nearest grid point
with spacing $2^{-54}$. A rounded load alone loses which side of the
instability the rib occupies. These static equations predict neither the
subsequent motion nor the strength of a fabricated vault.
