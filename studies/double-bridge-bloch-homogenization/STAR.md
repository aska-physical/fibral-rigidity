# A sharp two-area reference

**MODEL.** In a unit cube put $A$ at the origin and $B$ at $(1,1,1)/2$. Connect $A$ to the eight reflected images of $B$ at $s/2$, $s\in\{-1,1\}^3$, and to its own three positive axial neighbours. Give the body diagonals spring stiffness 1 and the axial bars stiffness $r$. This is a separate two-site design. Its role is to distinguish a limitation of the six-site geometry from one imposed by the available fibre volume.

## PROVEN · Stiffness and pressure

Divide the engineering tensor by $E_1\bar\rho$. For any periodic axial truss at zero prestress, the affine tensor in Kelvin coordinates is a convex combination of outer products of $n\otimes n$ with itself, weighted by bar volume. Each such vector has squared norm 1, with $1/3$ on the unit dilation $I/\sqrt3$ and $2/3$ on its orthogonal complement. Relaxation subtracts a positive semidefinite matrix. Taking the two projected traces separately gives

$$
3K\le1/3,\qquad 10G_V\le2/3.
$$

The second trace is $10G_V$ because Kelvin coordinates multiply each engineering shear diagonal by two. Thus an isotropic cell can at most reach $(1/9,1/15)$ simultaneously.

Pin $A$. Opposite diagonals cancel the internal-strain coupling, and the internal block is $(8/3)I$. The exact Schur complement in [test_star.py](test_star.py) gives

$$
(C_{11},C_{12},C_{44})=\frac{(r+2/3,2/3,2/3)}{6+3r}.
$$

All mixed shear entries vanish. Isotropy requires $r=4/3$, or $A_{\rm axis}/A_{\rm body}=8/(3\sqrt3)$ since $h=E_1 A/L$. Two areas are necessary and sufficient in this family. The isotropic tensor has rank six, $C_{11}=1/5$, $C_{12}=C_{44}=1/15$ and Zener ratio one. Both projected trace bounds are equalities. The bulk and shear fractions of the study's isotropic solid/void HS reference are $407/1200$ and $533/1650$.

**MODEL · Member failure.** At $\bar\rho=1/20$, set $A=hL/200$ in the indicated spring units since $\sum hL^2=10$. The two areas are $1/150$ and $\sqrt3/400$. For the K13D2U inputs and $\eta=19/21$, $A/L^2>1/200$ and $\pi>3$ put Euler above 350 MPa. The rational shell enclosure at $R/t=10$ also clears 350 MPa. Every bar sees the imposed hydrostatic strain. The assumed kink stress is reached simultaneously, giving $P/\bar\rho=350/3$ MPa. Indeed the trace of the average compressive stress equals the sum of member compressive stresses weighted by member volume per unit cell, so this also saturates the common member cap under hydrostatic loading. This is a first-member calculation. The optical calculation below uses zero load.

**PROVEN · Matched comparison.** At $t=2-\sqrt2$ divide each entry of $(1/9,1/15,1/3)$ by the corresponding row to get the three gain factors over the equal-area baselines. Here $G_H$ is the Hill estimate and the last column divides specific pressure by 350 MPa. The baseline tensors need not be isotropic.

| Baseline | $K$ | $G_H$ | $P/(350\bar\rho)$ |
| --- | --- | --- | --- |
| Single | $(6+4\sqrt2)/135$ | $(3+2\sqrt2)/450$ | $(1+\sqrt2)/15$ |
| Six ties | $(1208+428\sqrt2)/18081$ | $(74687+24821\sqrt2)/2057790$ | $(20+6\sqrt2)/123$ |

All six ratios strictly exceed one, checked directly from the baseline tensors. Exceeding the kink-only baseline pressures suffices even if another cap lowers a baseline.

## PROVEN · All phases

For unit nodal mass, restrict the Bloch form to $u_A=0$. It is $(8/3)I$ on this three-dimensional subspace, hence $\lambda_4\ge8/3$ by min–max. At $X=(\pi,0,0)$ the mixed block cancels by sign parity. The eigenvalues are $8/3$ five times and $8$ once. The floor is sharp and branches three and four meet.

For a zero mode write $z_j=\exp(ik_j)$ and $Z_s=\prod_{s_j=-1}z_j^{-1}$. Axial bars force $(u_A)_j=0$ on every active coordinate $z_j\ne1$. The eight other equations give $s\cdot u_A=Z_s\,s\cdot u_B$. For any inactive index $i$, multiply by $s_i$ and average over the inactive signs at fixed active signs. Then $(u_A)_i=Z_s(u_B)_i$. Away from $\Gamma$ changing an active sign changes $Z_s$, forcing both components to vanish. Now $u_A=0$, so all eight equations give $u_B=0$. At $\Gamma$ only common translations remain.
