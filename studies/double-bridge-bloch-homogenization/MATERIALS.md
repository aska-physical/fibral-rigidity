# Which members have to change?

**PROVEN in the axial-bar model.** A reflected pair of skew bridges can restore shear and still leave too little of it. With all 24 such bridges the weaker of the two cubic shears is below $1/21$ in units of $\bar\rho E_1$, even with arbitrary positive area ratios between the three orbits. The six-tie control already has Hill shear above $53/1000$. Adding a complete orbit of pore chords opens a two-tier solution. Keeping every member at the same area requires a further change within this menu, a joint at the centre with six radial spokes.

## The comparison

**MODEL.** Take the [repository cell](../../PROOF.md) of side 2 at $0<t<1$. Retain its twelve octahedron edges of relative area 1 and three axial bridges of relative area $\alpha$. For each ordered $i\ne j$ and each $s,r=\pm1$, add a skew member of relative area $\beta$ from $st e_i$ to $2s e_i+rt e_j$. The two choices of $r$ carry opposite transverse projections across the same face. This is the double bridge. The optional chord orbit joins $st e_i$ to $2s e_i+(t-2)r e_j$ for $i<j$, all four signs, area $\beta$. Spokes join the origin to every $st e_i$ with area 1. All bars are bilateral. Only the listed endpoints act as joints. Crossing centrelines can require offsets or extra joints in hardware, and the model neglects contact, joint volume, bending and those offsets. Equal area is a tow budget constraint.

Write $V=\sum A_e L_e$ for volume in relative area units. Scale each area by $8\bar\rho/V$, with $\bar\rho=1/20$ and fibre fraction within each member $3/5$. Below, $C,K,G$ are divided by $\bar\rho E_1$ and $P$ is macroscopic hydrostatic pressure divided by $\bar\rho$ in MPa, at the first compressive member cap. Each baseline has equal areas at $t=2-\sqrt2$. The six-tie baseline uses the [audit](../prestress-bracing-audit/) choice $r=-1$ on each chord plane and continuum $E_1 A_e/L_e$ throughout.

**PROVEN / CHECKER.** Entries are rounded for reading. The tests use rational enclosures of the exact expressions. The last two rows strictly improve all three coordinates relative to both controls and trade shear against bulk and pressure with each other.

| Family | Bars | $K$ | Hill $G$ | $P$, $\eta=19/21$ | $P$, $\eta=99/100$ |
|---|---:|---:|---:|---:|---:|
| Single bridge | 15 | 0.086347 | 0.012952 | 56.332 | 36.483 |
| Six ties | 21 | 0.100287 | 0.053353 | 81.056 | 52.495 |
| Double bridge, equal | 39 | 0.109493 | 0.044362 | 58.704 | 38.019 |
| Double plus chords, two tiers | 51 | 0.110795 | 0.054074 | 106.822 | 69.182 |
| Double plus chords and spokes, equal | 57 | 0.108774 | 0.061349 | 93.217 | 60.371 |

Both controls are anisotropic. The three double-bridge rows impose **exact isotropy** $D=C_{11}-C_{12}=2C_{44}$, with $K,C_{44}>0$, hence rank six. For the equal-area designs take any zero of $D-2C_{44}$ in $(0.89993456,0.89993457)$ without additions or $(0.67711060,0.67711061)$ with both additions. For the two-tier design take $t=10/17$ and $\alpha=\beta=h$ in $(0.53942444,0.53942445)$. In every case the residual is continuous and changes from strictly positive to strictly negative. All comparisons hold throughout each enclosing interval when evaluated at an isotropic root. The endpoints themselves need not be isotropic. Even rational $t$ can give irrational stiffness through $t\sqrt2$. The certificates operate over rationals, enclosing radicals with integer square roots.

For $s_2=\sqrt2$ the exact control triples $(K,G_H,P/350)$ at $\eta=19/21$ are

$$
\left(\frac{6+4s_2}{135},\frac{3+2s_2}{450},\frac{1+s_2}{15}\right),\qquad
\left(\frac{1208+428s_2}{18081},\frac{74687+24821s_2}{2057790},\frac{20+6s_2}{123}\right).
$$

For either winning cell the limiting strain factor is $y/t$ as defined below. Hence the exact gain factors over six ties are $18081K/(1208+428s_2)$, $2057790 C_{44}/(74687+24821s_2)$ and $369Kt/[y(20+6s_2)]$. These exceed $(1.104,1.013,1.317)$ for two tiers and $(1.084,1.149,1.150)$ for equal areas. No optimisation of the controls over $t$ or grading is presumed.

**KNOWN / MODEL.** The [solid/void Hashin–Shtrikman formula](../../verify.py) with isotropic solid modulus $E_1$ and $\nu=3/10$ gives the specific reference $(400/1221,110/533)$. The spoke design reaches about 33.2% and 29.7% respectively. This reference uses an isotropic surrogate for comparison with aligned unidirectional bars.

## Schur reduction

**PROVEN.** For each bar vector $d$, periodic joint increments $u$, strain $\epsilon$, and $L_e=|d|$, twice the elastic energy with unit longitudinal modulus is

$$
\sum_e \frac{A_e}{L_e^3}
\left[d\cdot(u_v-u_u)+d^\top\epsilon d\right]^2 .
$$

Minimise over $u$ and divide by $V$. In engineering order $xx,yy,zz,xy,xz,yz$, the normal block is $DI+(K-D/3)\mathbf1\mathbf1^\top$, the shear block $C_{44}I$, and all cross entries including $C_{14}$ vanish. For each complete orbit this follows by coordinate reflections and permutations. The half orbit is treated below. Thus

$$
G_V=(D+3C_{44})/5,\quad G_R=5DC_{44}/(4C_{44}+3D),\quad
G_H=(G_V+G_R)/2,\quad A_Z=2C_{44}/D .
$$

Use the continuous zero-shear limit for the singular control. Set

$$
L=\sqrt{(2-t)^2+t^2},\quad a=(2-t)/L,\quad b=t/L,\quad T=\sqrt2(2-t),
$$

$$
x=1/(t\sqrt2),\quad z=\alpha/[2(1-t)],\quad w=\beta/L,\quad
v=\beta/T,\quad j=1/t .
$$

Set $w,v,j$ to zero for absent skew bars, chords or spokes respectively. By inversion and convexity one can take total site displacements within a cell to be opposite on opposite sites, with the centre fixed. For normal strains $e_i$ write these displacements as $\pm Y_i e_i^{\rm axis}$ by reflection symmetry. Twice the energy is

$$
2x\sum_{i<l}(Y_i+Y_l)^2+4z\sum_i(e_i-Y_i)^2+
4w\sum_{i\ne l}[a(2e_i-Y_i)+bY_l]^2
+2v\sum_{i<l}[2(e_i+e_l)-Y_i-Y_l]^2+2j\sum_iY_i^2 .
$$

Permutation symmetry separates the trace and trace-free subspaces, so on either one set $Y_i=y e_i$. For unit dilation, dividing by 12 gives

$$
(2x+j/2)y^2+z(1-y)^2+2w[2a-(a-b)y]^2+2v(2-y)^2 .
$$

Use its minimiser $y=[z+4wa(a-b)+4v]/[2x+j/2+z+2w(a-b)^2+2v]$ in the pressure calculation. The minimum times $4/(3V)$ gives $K$. On a trace-free input the minimum per squared norm gives

$$
VD=4z+32wa^2+8v-
\frac{(4z+16wa^2+8wab+4v)^2}{2x+2j+4z+8w(1+ab)+2v}.
$$

For unit engineering shear in one plane, the only required motions are equal transverse shifts $q$ at its two positive sites, by reflection parity and interchange symmetry. Thus

$$
VC_{44}=8\min_q [xq^2+w(b+(a-b)q)^2+v(1-q)^2].
$$

These scalar minimisations are the symmetry blocks of the nodal Schur complement. The test assembles all Cartesian rows separately and row-reduces the entire internal system over an algebraic number field. At $t=10/17$ with $h$ common to all external bars and no spokes, $V(D-2C_{44})/h$ has a quadratic numerator $Ah^2+Bh+C$ with $AC<0$ and positive denominator coefficients. The exact design therefore uses $h=(-B+\operatorname{sign}(A)\sqrt{B^2-4AC})/(2A)$. The checker extracts the coefficients from the displayed expressions.

For six ties the four intra-plane extensions have mean $m=(Y_i+Y_l)/\sqrt2$. Their three zero-mean components are free. Two are the two projections of the relative translation of the site pairs and the third is their symmetric transverse shift. Across three planes the six translation differences are independent, two per Cartesian component. Write the two extensions on chord-bearing rows as $c\pm d$, the other two as $2m-c\pm f$. The chord extensions are $\sqrt2(e_i+e_l\pm\gamma)-(c\pm d)$ in a consistent sign order with engineering shear $\gamma$. Minimising first in $f$ gives zero. Eliminating $c,d$ in these six squares gives the same normal expression with $v=xu/(2x+u)$ for actual tie spring $u=\beta/T$, and $VC_{44}=4xu/(x+u)$. This accounts for the absence of normal-shear coupling despite the asymmetric selection.

## Why grading alone fails

**PROVEN.** Keep just the double bridge. Let $r=(2-t)/t=1+p$, $R=1+r^2$, $W=w/x>0$. Trial shifts $Y_i=e_i$ for trace-free normal strain and $q=0$ for shear give

$$
VD\le x[2+8W(1-r/R)],\qquad VC_{44}\le 8xW/R,\qquad Vx\ge12(1+RW).
$$

Since $x^2=(r+1)^2/8$, having both $D/2$ and $C_{44}$ at least $1/21$ requires

$$
A=21(r+1)^2[R+4W(R-r)]-96R(1+RW)\ge0,
\qquad B=21(r+1)^2 W-12R(1+RW)\ge0.
$$

Here $B(0)<0$ as a function of $W$, so $B_W=36-12p-75p^2-48p^3-12p^4>0$, implying $0<p<1$. Then $A_W=-48-96p-12p^2+36p^3-12p^4<0$, whereas

$$
AB_W-BA_W=-63(p+2)^3R(4p^3+8p^2-7p+2)<0 .
$$

The quadratic $8p^2-7p+2$ has negative discriminant. The sign contradicts $A,B\ge0$.

**PROVEN / CHECKER.** Within the two optional orbits, spokes alone at equal area give $C_{44}\le8t^2/(L^3 V)\le8/[\sqrt8(36\sqrt2+6)]<53/1000$ since $L\ge\sqrt2$ and $V\ge(36\sqrt2+6)t$. With chords alone and equal areas the checker bisects the entire closed unit interval in $t$. It clears the apparent endpoint poles in $VD$ by combining the two terms over a common denominator and multiplying numerator and denominator by $t(1-t)$, and in $VC_{44}$ by multiplying the scalar Schur fraction through by $t$. Every leaf proves either $C_{44}<53/1000$ or $D\ne2C_{44}$. An unresolved leaf fails. Hence both additions are necessary for an equal-area win within this menu. One addition and one extra area tier suffice for the graded win.

## Compression

**MODEL / CHECKER.** Use [the pinned K13D2U assumptions](../../data/carbon_fibers.json) and [the repository tube model](../../PROOF.md) with $E_1=562400$ MPa, $E_2=8000$ MPa and $\nu_{12}=0.30$. The axial, intra, skew, chord and spoke strain factors under unit dilation are respectively $(1-y)/(1-t)$, $y/t$, $[2a-(a-b)y]/L$, $(2-y)/(2-t)$ and $y/t$. For six ties the intra factors become $2(xy+u)/[(2x+u)t]$ and $2[(x+u)y-u]/[(2x+u)t]$, and the chord factor becomes $2x(2-y)/[(2x+u)(2-t)]$.

With these positive factors $f_e$, first-cap pressure is $P=3K\min_e(\sigma_e/f_e)$. For actual area $A'_e=8\bar\rho A_e/V$, pin-ended Euler stress is $\pi E_1 A'_e(1+\eta^2)/[4L_e^2(1-\eta^2)]$. Even $\pi>3$ certifies that it clears the controlling cap on every member in the table. At mid-radius to wall ratio 10, the repository estimate using the [SP-8007](https://ntrs.nasa.gov/citations/20205011530) knockdown exceeds the assumed 350 MPa kink limit. At ratio 99.5 the shell controls between 226.67 and 226.68 MPa. The exponential in the knockdown is enclosed by the degree 15 and 14 alternating Taylor sums. This is a comparison of first member limits under linear hydrostatic loading. Load-dependent collective instabilities and physical joint failure can intervene earlier.
