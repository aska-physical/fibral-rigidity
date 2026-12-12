# Squared distances, Gram matrices and stress inertia

**Operator map.** The common object with
[Foundation-0/rigid-realizations](https://github.com/Foundation-0/rigid-realizations)
is the linear measurement of squared distances on a Gram matrix. The formulas
below concern finite, unpinned bar frameworks. All sign and rank tests use
rational arithmetic on rational inputs. Realizability means existence of
**real** coordinates.

## From distances to a cone and a rank bound

For an edge $e=ij$, let $b_e=e_i-e_j$ in the standard vertex basis. With
centered coordinate rows $P$ and $G=PP^\top$, the measurement and its adjoint
under the trace pairing are

$$
\mathcal A(G)_e=b_e^\top G b_e,
\qquad \mathcal A^*(\omega)=\sum_e\omega_e b_e b_e^\top=\Omega,
\qquad \omega^\top\mathcal A(G)=\operatorname{tr}(\Omega G).
$$

Prescribed squared lengths $s$ are feasible in dimension $d$ exactly when
$\mathcal A(G)=s$ admits $G\succeq0$, $G\mathbf1=0$, $\operatorname{rank}G\le d$.
Factorization gives the reverse implication. For complete symmetric hollow
squared distances $D$, centering fixes $G=-JDJ/2$ with
$J=I-\mathbf1\mathbf1^\top/n$. For partial distances, a failed candidate
completion alone leaves feasibility open.

Two equivalent ways to inspect **complete** data are useful here.

* Anchor at vertex $0$ and form $H_{ij}=(D_{0i}+D_{0j}-D_{ij})/2$ for
  $i,j>0$. This is the Gram matrix of differences. For a split
  $H=\left(\begin{smallmatrix}B&C\\ C^\top&F\end{smallmatrix}\right)$,
  require $B\succeq0$ and solve $BX=C$. If a column of $C$ pairs
  nontrivially with $\ker B$, varying that null direction gives both signs
  of the quadratic form. Otherwise block elimination gives a congruence to
  $B\oplus(F-C^\top X)$. Check PSD of both blocks and add their ranks.
* For $k$ other vertices and the anchor, let $D_S$ be their distance
  submatrix and $H_S$ the corresponding $k\times k$ anchored Gram matrix.
  Subtracting the anchor row and column from the other vertex rows and
  columns gives the Cayley–Menger identity

$$
\det\begin{pmatrix}0&\mathbf1^\top\\ \mathbf1&D_S\end{pmatrix}
=(-1)^{k+1}2^k\det H_S .
$$

Thus all anchored principal minors must be nonnegative after undoing the
signed factor. Under PSD, the largest order of a positive principal minor
gives the rank (zero if none). A single vanishing determinant is insufficient.

## From the adjoint to the restricted Hessian

Stack rows $V_i$ of a velocity matrix $V$ into a vector $v$. Differentiating
$\mathcal A(PP^\top)/2$ gives $(Rv)_e=(p_i-p_j)\cdot(V_i-V_j)$.
Hence equilibrium $R^\top\omega=0$ is $\Omega P=0$. A PSD $\Omega$
with $\omega^\top s<0$ separates $s$ from **every** feasible Gram matrix,
even without the rank bound. At equilibrium for realized data the pairing
is instead zero. A nonzero PSD stress then exposes a face containing $G$.

Let the columns of $M$ represent $\ker R$ modulo Euclidean motions. For
$v=Mc$ the adjoint gives

$$
c^\top M^\top(\Omega\otimes I_d)Mc
=\operatorname{tr}(\Omega VV^\top)
=\omega^\top\mathcal A(VV^\top).
$$

Equilibrium and $\Omega\mathbf1=0$ annihilate rotations and translations,
so changing quotient basis preserves inertia by congruence. A second-order
extension must satisfy $Ra=-\mathcal A(VV^\top)$. This is solvable exactly
when the pairing vanishes for **every** equilibrium stress. Strict positivity
on all nonzero $c$ for one stress rules out every such extension.

**Example.** Take the complete graph on $(0,0),(2,0),(0,2),(2,2)$ and
attach $(1,0)$ to just the first two points. Set $u=(1,1,0,0,-2)^\top$,
$z=(1,-1,-1,1,0)^\top$. Both annihilate the affine coordinate columns.
Then $\Omega=uu^\top-zz^\top$ has zero row sums, vanishes on nonedges
and is indefinite since $u\perp z$. The square with both diagonals is
infinitesimally rigid. The only remaining motion modulo rigid motions is
vertical velocity at the midpoint. A unit such velocity gives reduced
energy $4$, so the reduced inertia (positive, negative, zero) is $(1,0,0)$
despite the negative stress direction in vertex space. The orthogonal
representative in [bridge.cert](../results/prestress/bridge.cert) moves
the four corners vertically at $-1/4$ and the midpoint at $1$. Its relative
speed is $5/4$, giving the recorded pivot $4(5/4)^2=25/4$.

**Scope.** Reduced positivity certifies a local obstruction.
It gives no global uniqueness or physical load rating. For fixed periodic
shifts, the edge vectors in $R$ include the shifts, while velocity differences
still use the incidence vectors. The finite identity $\Omega P=0$ and the
finite distance-cone argument do not transfer unchanged. This comparison
makes no claim about software compatibility or tests in the other repository.
