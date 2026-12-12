# Exact prestress and second-order certificates

**MODEL / CHECKER.** A single periodic cell can pass the prestress test while
an alternating mode in a larger period has negative energy. In a fully braced
$F_3(3/5)$ model with fixed cross stress $-2$, a checkerboard confined to one
layer first has positive energy for tie stress $w>1/5$. Positivity on the
**entire eight-dimensional mechanism space** of that period requires $w>1/2$.

These are signed bar force densities in fixed-period kinematics. The results
concern the specified equilibrium stresses. They give no material strength,
cable slack, failure load, variable-cell or infinite-lattice guarantee. The
[bracing study](../studies/prestress-bracing-audit/README.md) calculates
homogenized moduli and cylindrical constraint ranks. Here the unknowns are
bar-framework velocities and accelerations at a given realization.

## Replay

Python 3.10+ uses the standard library. GCC needs `__int128` and checked
arithmetic builtins. Run from the repository root.

```sh
export CUDA_VISIBLE_DEVICES=""
python3 -I -B stress_cert.py
python3 -I -B stress_cert.py --emit f3_layers > /tmp/layers.cert
python3 -I -B stress_cert.py --check /tmp/layers.cert

gcc -std=c11 -O3 -Wall -Wextra -Werror c/stress_cert_verify.c -o /tmp/stress-verify
/tmp/stress-verify results/prestress/*.cert
for flags in "-I -B" "-I -O -B" "-I -B -W error"; do
  STRESS_VERIFY=/tmp/stress-verify python3 $flags tests/test_stress_cert.py
done

gcc -std=c11 -O1 -g -Wall -Wextra -Werror -fsanitize=address,undefined \
  -fno-sanitize-recover=all -fno-omit-frame-pointer -no-pie \
  c/stress_cert_verify.c -o /tmp/stress-san
STRESS_VERIFY=/tmp/stress-san python3 -I -B -W error tests/test_stress_cert.py
```

`PASS` means that the proof checks. A valid proof may demonstrate a
negative direction. The default Python command also reconstructs every
[named example](../prestress/examples.py) and compares its bytes with
[the committed data](../results/prestress/). Both standalone readers
verify the supplied graph, stress and optional checker claim. Pin the
input separately when its identity matters.

To certify another framework, use rational coordinates, ordered zero-based
vertex pairs and one stress per edge. The optional third edge field is
a vector shift. Here the triangle has an extra joint at its base midpoint.

```python
from pathlib import Path
from prestress.exact import Framework
from prestress.certificate import export, verify

frame = Framework([(0, 0), (2, 0), (0, 2), (1, 0)],
                  [(0, 1), (0, 2), (0, 3), (1, 2), (1, 3)])
data = export(frame, (-1, 0, 2, 0, 2))
Path("triangle.cert").write_bytes(data)
print(frame.dimensions, verify(data).inertia)  # (4, 3, 1, 1) (1, 0, 0)
```

## What is proved

Let $\ell_e=p_j+s_e-p_i$ for bar $e=ij$, with constant shift $s_e$.
Use $f_e=\|\ell_e\|^2/2$, $R=Df$ and $b_e(v)=\|v_j-v_i\|^2$. Then

$$
(Rv)_e=\ell_e\cdot(v_j-v_i),\qquad
f''_e(p(t))\big|_{t=0}=(Ra)_e+b_e(v)
$$

for velocity $v$ and acceleration $a$. The code computes both right and
left nullspaces by rational row reduction. Take $T$ to be the space of
translations and infinitesimal rotations in the free case, or translations
for a fixed lattice. Project out exactly $\dim T$ using the constraints
$v\perp T$. A spanning free configuration has $\dim T=d(d+1)/2$.
The matrix $M$ has columns spanning $\ker R\cap T^\perp$, so
$m=nd-\operatorname{rank}R-\dim T$. With $m=0$ we have first-order rigidity.

An equilibrium stress satisfies $R^\top\omega=0$. Let $B$ be the oriented
edge incidence matrix. The stress matrix and reduced Hessian are

$$
\Omega=B^\top\operatorname{diag}(\omega)B,\qquad
H=M^\top(\Omega\otimes I_d)M,\qquad
c^\top Hc=\omega^\top b(Mc).
$$

Python constructs $H$ by relative velocities. C multiplies by the assembled
vertex matrix. Both require a complete, independent, gauge-fixed basis.
Rational symmetric elimination gives an invertible $U$ with
$UHU^\top=\operatorname{diag}(D)$. With ordinary pivots $U=L^{-1}$ in
$LDL^\top$ elimination. A symmetric exchange can move a nonzero diagonal
into position. If all remaining diagonals vanish and $h_{ij}\ne0$, replacing
$e_i$ by $e_i+e_j$ gives pivot $2h_{ij}$. Only a zero trailing block is
counted entirely as null. The verifiers check the congruence and rank of
$U$ directly. Inertia is always ordered **positive, negative, zero**.

**Positive case.** If all pivots are positive, no nonzero $v=Mc$ can have
$Ra=-b(v)$, since pairing with $\omega$ would give $0=-c^\top Hc$.
For free frameworks, adding a rigid velocity preserves the pairing because
$\Omega$ kills the affine coordinates. See the
[Gram operator map](RIGID_REALIZATIONS_BRIDGE.md). This is the bar case of
[Connelly and Whiteley, SIAM J. Discrete Math. 9 (1996), 453–491](https://doi.org/10.1137/S0895480192229236).

To see the energy implication directly, write $\Delta f=f(q)-f(p)$ and take
$E=\omega^\top\Delta f+k\|\Delta f\|^2/2$. Its gradient vanishes at $p$
and its Hessian is $\Omega\otimes I_d+kR^\top R$. Split $T^\perp$ into
$M$'s image and its orthogonal complement. The first block is positive
definite, and $R^\top R$ is positive definite on the complement. Taking
the Schur complement of the first block gives positivity for sufficiently
large $k$. The strict local minimum on this slice isolates $p$ modulo
rigid motions since every equal-length configuration has $E=0$.
`frame.form(weights, basis, stiffness=k)` tests a specified $k$ in this
normalization. For `bridge.cert` on $T^\perp$, $k=1/10$ gives inertia
$(5,2,0)$ and $k=1$ gives $(7,0,0)$.

**Scope.** This is local rigidity. For instance, add a fourth corner
$(2,2)$ to the triangle example above, joining it only to the base ends
with zero stress. The reduced inertia stays $(1,0,0)$. Reflecting that
corner alone to $(2,-2)$ preserves every bar but changes its distance to
$(0,2)$. Thus global uniqueness would be a false conclusion.

**Non-positive case.** A non-positive pivot supplies a nonzero soft
direction $v=MU^\top e_k$. The exporter prefers the named checker motion
when it already has non-positive energy. It solves exactly

$$
R^\top(Ra+b(v))=0,\qquad y=Ra+b(v).
$$

* `flex` supplies $(v,a)$ with $y=0$. This certifies a second-order flex.
  A finite path requires further information.
* `blocked` supplies $(v,a,y)$ with $R^\top y=0$ and
  $y^\top b(v)=\|y\|^2>0$. The acceleration minimizes the squared residual.
  Every acceleration has the same nonzero pairing with $y$, so this
  velocity has no second-order extension. Other velocities remain open.

The four-bar square extends. The midpoint triangle with **zero** stress
has the same zero pivot but its only mechanism is blocked by another
stress. Negative energy also precludes a second-order extension by
pairing with the given stress itself.

## Two sharp period obstructions

[The lattice constructor](../prestress/lattice.py) uses the fully braced
geometry of `verify.py::build_fn_bars`. Cells $z\in\mathbb Z^d$ have
points $2z+s t e_i$ for signs $s=\pm1$. For every pair of axes $i<j$
and signs $s,r$, join $(i,s)$ to $(j,r)$ within the cell and also to
the same label in cell $z+s e_i-r e_j$. The latter bar is a pore tie.
Cross bars join $(i,+)$ to $(i,-)$ in cell $z+e_i$. Intra, tie and cross
weights $u,w,c$ balance at every joint exactly when

$$
c=(d-1)\frac{tu-(2-t)w}{1-t}.
$$

Indeed each other axis contributes $2(tu-(2-t)w)$ along the signed
radial axis and the cross contributes $-2(1-t)c$. In the examples $t=3/5$.

### A primitive cell misses negative energy

In two dimensions set $u=\lambda$, $w=-1$. This is a signed bar example
with **compressed ties**. Put $J e_x=e_y$, $J e_y=-e_x$. The primitive
cell has just one mechanism, the motif rotation $sJ e_i$, with energy
$20(\lambda+1)$. On the two-cell quotient the velocity
$(-1)^{z_x+z_y}sJ e_i$ stretches no bar to first order. Cross endpoints
move together and the other bars have squared relative speed 2. Its
total energy is $16(\lambda-1)$. A second alternating mode replaces $J$
by $\operatorname{diag}(1,-1)$ with the same energy. At $\lambda=0$,
the primitive inertia is $(1,0,0)$ and the doubled inertia is $(1,2,0)$.
At $\lambda=1$ the two alternating modes are null. At $\lambda>1$ both
are stabilized. Scaling $(u,w)=(1,-1)$ together leaves them null for all
scales, as checked on the rectangular $2\times2$ period.

Every period of the alternating field must have even coordinate sum.
This subgroup has index two, so eight vertices are minimal for this
pattern on $F_2$. The minimality claim is relative to this motif.

### A silent layer and a distinct full-space threshold

In three dimensions keep $c=-2$, let the tie stress be $w=\lambda$
and take $u=(7\lambda-2)/3$. In the four-cell quotient use

$$
v_{z,i,s}=(-1)^{z_x+z_y}\mathbf 1_{z_3\ {\rm even}}\,sJ e_i,\qquad J e_3=0.
$$

An $xy$ tie preserves parity and layer. The moving endpoint of an $xz$
or $yz$ tie moves perpendicular to its plane. Cross endpoints have
equal velocities. This proves $Rv=0$ with a completely stationary
neighboring layer. Its period subgroup requires even $z_x+z_y$ and
even $z_3$, hence index four is minimal for this field. There are
24 vertices, 108 bars, rank 61 and 47 independent self-stresses.
Two active cells give

$$
Q_{\rm layer}=32(u+w)=\frac{320\lambda-64}{3}.
$$

To verify the **whole** space, index cell signs by
$\eta=(a,a,b)$ with $a,b\in\{-1,1\}$. Use the rotation in coordinate
plane $ij$ multiplied by $\prod_k\eta_k^{z_k}$ whenever
$\eta_i=\eta_j$. There are $3+1+1+3=8$ such vectors. Exact rank checks
show they span $M$. Per cell the intra and tie contributions sum to
$16(u+w)$. Cross bars add $8c$ for the equal-positive pair and zero
for the equal-negative pair. Distinct characters cancel in the mixed
terms, and distinct coordinate planes are orthogonal by sign symmetry.
The tests also verify the entire diagonal matrix for the two independent
stress choices $(u,w)=(1,0),(0,1)$. Linearity extends this check to the
full stress family. Four modes of each type give the following result.

| Tie stress $\lambda$ | Inertia on $M$ | Layer energy |
| --- | --- | --- |
| $0\le\lambda<1/5$ | $(0,8,0)$ | negative |
| $1/5$ | $(0,4,4)$ | zero |
| $1/5<\lambda<1/2$ | $(4,4,0)$ | positive |
| $1/2$ | $(4,0,4)$ | positive |
| $\lambda>1/2$ | $(8,0,0)$ | positive |

The second threshold follows from
$16(u+w)+8c=16(u-w)/(1-t)=80(2\lambda-1)/3$ per cell.
Neither equality gives strict positivity.

## Portable proof format

`stress-v1` is an ordered ASCII token stream with whitespace separators
and no trailing fields. Rectangular arrays are row-major. Let $h=nd$
and let $e$ denote the bar count. Brackets below give scalar counts.

```text
stress-v1 d n e periodic
points [n*d]
edges [e records of i j shift[d] weight]
dimensions rank dimT m dimStress
omega [n*n]
modes [m*h]
form [m*m]
transform [m*m]
pivots [m]
inertia positive negative zero
witness none | flex v[h] a[h] | blocked v[h] a[h] y[e]
checker none | cells v[h] direction[e] A B root
end
```

* `periodic` is 1 iff any physical shift is nonzero. Use a fixed lattice
  with translations as the trivial motions in that case. Require
  $0\le i<j<n$, unique shifted bars and nonzero bar lengths.
* `modes` stores $M^\top$. `transform` stores $U$. The three alternatives
  on the witness line are mutually exclusive. `none` requires $m$ positive
  pivots. A checker has its own velocity, which can differ from the witness.
* `cells` is 2 for total parity, or 4 for the planar square or layered
  quotient. Motif offsets in cell units are $0,e_1$ followed, for four
  cells, by $e_d,e_1+e_d$. Signs are $(+,-)$, $(+,-,-,+)$ or $(+,-,0,0)$.
  Shifts are twice integer period vectors. Both readers check the offsets,
  velocity pattern, shift parity, first variation, and equilibrium of the
  direction $g$. For the **increment** $\delta$ from the supplied stress,
  $Q_{\omega+\delta g}(v)=A+B\delta$. The stored root is $-A/B$,
  or `flat` when $B=0$. Then $A$ determines the sign for all increments.
* Counts and indices are unsigned decimal. A rational is an integer or a
  reduced fraction with denominator greater than one, without leading
  zeros, plus signs or negative zero. The interchange bounds are 1 MiB,
  $1\le n\le64$, $e\le192$ and scalar numerator magnitudes and denominators
  at most $2^{127}-1$. Python uses unbounded intermediate integers. GCC
  rejects checked intermediate overflow, so a valid larger computation
  can exceed its capacity. An overflow gives no mathematical verdict.
