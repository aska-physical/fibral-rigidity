# What a single octahedron can certify

**MODEL.** Count the eigenvalues of the unweighted nodal stiffness in increasing order with multiplicity. A bar from site $a$ to site $b$ in period $n$ contributes

$$
(E_1 A_e/L_e)\left|\hat d_e\cdot(e^{i k\cdot n}u_b-u_a)\right|^2
$$

to the Bloch form. Frequencies squared have this interpretation for unit masses. Use an internal spring as the unit, so any tabulated spring $w_e$ corresponds to area proportional to $w_e L_e$. Multiplying all springs by $8\bar\rho E_1/\sum w_e L_e^2$ restores the matched-density scale for a cell of side 2. All floors below hold simultaneously on $[-\pi,\pi]^3$ at zero prestress.

**PROVEN.** Even all twelve pore chords together give $\lambda_4(0)=0$. Each chord is parallel to the intra-cell edge between the same sites, up to sign. At $\Gamma$ its extension therefore vanishes on every infinitesimal rotation of the octahedron. Axial connectors also vanish there on rotations. This applies to the six-tie subset, despite the positive macroscopic tensor. A pure chord example is a necessary zero control.

## Transferring the endpoint inequality

**PROVEN.** Let $h$ be the twelve internal springs on 18 displacements. Write $R$ for three orthonormal rotations and $G$ for the orthogonal projection off translations and rotations. The spectrum of $h$ is $0,1,2,3,4$ with multiplicities $6,5,3,3,1$. Work on the fixed codimension-three space orthogonal to translations. A bound there implies the same bound on $\lambda_4(k)$ by min–max, even when the acoustic eigenspace has rotated at $k\ne0$.

First retain only skew bars directed cyclically from axis $i$ to axis $j=i+1$ modulo three, all four signs per pair. Their sum $B$ is positive semidefinite. Write $A=R^*BR$ and $Y=GBR$. Whenever $A>0$, the Schur complement gives

$$
h+B\succeq
\begin{pmatrix} A&Y^*\\Y&h+YA^{-1}Y^*\end{pmatrix}
$$

in rotation and support coordinates. For $0<\ell<1$, subtract $\ell I$ and eliminate the support block. The resulting condition for the right side is

$$
A[A+Y^*(h-\ell G)^{-1}Y]^{-1}A\succeq \ell I,
\qquad
Y^*(h-\ell G)^{-1}Y\preceq A^2/\ell-A .
$$

These are equivalent by inversion. All inverses on the support act only there.

For $D=h-\delta G$ on the relevant spectral subspace, let $0<g\le D\le M$. The polynomial $(D-gG)(MG-D)\succeq0$ gives by congruence with $D^{-1/2}$

$$
D^{-1}\preceq ((M+g)G-D)/(Mg).
$$

For a coupling column $y$ set $m=y^*y$, $T=y^*Dy$ and let $S$ be the permitted value of $y^*D^{-1}y$. If $MS>m$, the secant test succeeds precisely when

$$
g\ge C=\frac{mM-T}{MS-m}.
$$

This is the [two-endpoint moment inequality](https://github.com/Foundation-0/point-charges/blob/ed34df98a7c7bc51a35bdb554bcd78d63034a68f/studies/lattice_spectral_gaps/plane/README.md#deriving-the-thresholds) with a compliance budget supplied by the Bloch Schur complement. Here $C$ is a sufficient local threshold. The global floor still requires a bound on every phase and on mixed columns.

The one-endpoint comparison uses the Knabe-style local square $D^2\succeq gD$, equivalently $D^{-1}\preceq G/g$ on the support. It needs $g\ge m/S$. The improvement in the inverse estimate is exactly $(T-gm)/(gM)$. It vanishes for coupling confined to the bottom eigenspace or as $M$ tends to infinity. The secant is tight precisely on the endpoint eigenspaces, by the scalar remainder $(d-g)(M-d)/(gMd)$. If the entire coupling is at $M$ and $S=m/M$, the denominator vanishes and the original scalar test is exact. These comparisons use the same patch and discarded positive terms. They make no claim of optimality among possible patches.

## A phase bound without sampling

**PROVEN / CHECKER.** Each skew direction is $s p e_i+r q e_j$ with $s,r=\pm1$, $p=(2-t)/L>q=t/L$, $L^2=(2-t)^2+t^2$. Let $c=\cos k_i$, $b=2pq$ and $w$ be the spring for this directed plane. Then $A$ is diagonal with entry $a(c)=w(1+bc)$. The matrices $Y^*h^nY$ are diagonal as well. For $n=0,1,2,3$ the entry is

$$
w^2[2^n d+(u+3^n v)(1-c^2)],\qquad
d=(p^2-q^2)^2,\quad u=p^2q^2,\quad v=(pq-2q^2)^2/3 .
$$

To see the splitting, write $u_i^s=f_i+s l_i$ at the two sites of each axis. The unit rotation has $(l_{ij},l_{ji})=(1,-1)/2$. Its skew extension is $-sr(p e^{is k_i}+q)/2$. Summing the four signed outer products leaves a symmetric transverse component of magnitude $w|p^2-q^2|$ at level 2. In the even variables the column, before removal of translations, is $iw\sin k_i$ times $(pq,q^2,0)$ on the $j$ components of sites $i,j$ and the remaining axis, repeated on both signs. On these three coordinates the patch acts as the star Laplacian centred at $j$. Projection on $(1,0,-1)$ and $(1,-2,1)$ gives the weights $u,v$ at levels 1 and 3. Distinct cyclic planes have distinct target coordinates and distinct odd transverse pairs. The breathing mode at 4 is absent. [The checker](optical.py) also multiplies the explicit Laurent matrices and checks all four moments, sufficient to recover the four spectral projections by interpolation.

Use $\delta=w(1-b)$ separately in each channel. For $\ell\le\min\delta$ the diagonal inverse contributions can only increase on replacing $\ell$ by their own $\delta$. Put $g=1-\delta>0$, $M=H-\delta$ with $H=4$ for the entire patch or $H=3$ on the coupled levels. Define

$$
F(j)=\frac{1-(j-1)/M}{g},\quad B_0=dF(2),\quad B_1=uF(1)+vF(3).
$$

For the one-endpoint calculation use $F(j)=1/g$. The inverse cost divided by $a(c)$ is bounded by $w[B_0+B_1(1-c^2)]/(1+bc)$. If $2(1-b)B_1\le bB_0$, its maximum is at $c=-1$ by $1-c^2\le2(1+c)$. The promised closed floor follows from the Schur test,

$$
\lambda_4(k)\ \ge\ \min_i \frac{\delta_i}{1+w_i B_{0,i}/(1-b)} .
$$

For both orientations take the average of two cyclic forms with doubled skew weights and the same internal springs. Each bounds the same codimension-three compression. Axial and pore springs can be restored by positivity. With the same internal patch and each external bar as a separate positive summand, Weyl addition yields only zero. The internal patch has six zeros, and each bar has seventeen, so any allocation of the three eigenvalue index increments among these summands still selects zeros.

## Comparisons

**PROVEN / VERIFIED.** All rows have axial spring $1/2$. At $t=6/7$ use $p=4/5,q=3/5$. The pore control takes all twelve chords at $1/4$. The cyclic row adds the twelve directed skew bars at $1/2$ to this control. Double and graded omit chords and use both orientations at $1/4$ or at $(1/4,1/3,1/2)$ in planes $xy,yz,zx$. Extra has $t=10/17$, skew springs $1/4$ in both orientations and chords at $1/5$.

| Cell | One endpoint | Both, $H=4$ | Both, $H=3$ | $\Gamma$ | $X$ | $M$ | $R$ | Minimum sampled on $32^3$ |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| Pore | 0 | 0 | 0 | 0 | 0.5 | 0.533635 | 0.279618 | 0 |
| Cyclic | 1/100 | 199/17400 | 149/12400 | 0.967376 | 0.967376 | 1.171600 | 1.301368 | 0.691844 |
| Double | 1/100 | 199/17400 | 149/12400 | 0.98 | 0.5 | 0.5 | 1.313859 | 0.407887 |
| Graded | 1/100 | 199/17400 | 149/12400 | 0.98 | 1 | 1 | 1.394269 | 0.487728 |
| Extra | 49/676 | 9121/109512 | 47285/538096 | 0.855030 | 0.9 | 0.9 | 1.375933 | 0.682590 |

The four point columns are rounded fourth eigenvalues in ascending order, counting multiplicity. Running [optical.py](optical.py) prints their exact algebraic values and isolating rational intervals at phases $(+++),(-++),(--+),(---)$. For example the cyclic value at $\Gamma$ is the smaller root of $20x^2-70x+49$. Only the final column uses floating eigensolves. The gap between that column and the bounds is substantial. [The two-site example](STAR.md) supplies a sharp floor and a counterexample to inferring frequency separation.

**PROVEN · The two isotropic designs.** The external springs of the [two-tier root](MATERIALS.md) exceed those of Extra after normalising the internal spring to one. The floor $47285/538096$ transfers directly. For the equal-area spoke root the interval check gives an outer-site floor above $74/1000$ using $H=4$ and $w=2t\sqrt2/L$. Keep the centre displacement $v_c$ in the dynamics. Impose mean zero only on the six outer sites $U$. Put $m_i=(u_{i,i}^++u_{i,i}^-)/2$. The spoke contribution is at least $2\sqrt2\|v_c-m\|^2$ and $\|v_c\|^2\le2\|v_c-m\|^2+\|U\|^2$. Hence the seven-site floor exceeds $37/1000$.

For these two designs the elastic matrix is also positive definite off $\Gamma$. A zero would be a translation $v$ plus rotation on each octahedron. For any active axis $i$ with $z=e^{ik_i}\ne1$, vanishing of the two transverse signs in its skew bars gives $v_i=0$ and $q(z-1)v_j=(pz+q)l_{ij}$. Using the opposite starting site gives the same left side with coefficient $p+qz$. Since $p>q$, $l_{ij}=v_j=0$. For pairs with inactive first axis the same equations at $z=1$ directly force $l_{ij}=0$. The spokes then fix the centre if present. This argument gives no positive uniform acoustic floor as $k$ tends to zero.
