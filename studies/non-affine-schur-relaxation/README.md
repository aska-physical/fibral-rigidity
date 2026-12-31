# Non-affine Schur relaxation in periodic spring networks

How much does internal relaxation change the energy? In the cross-braced
square, the affine calculation overestimates the energy for every nonzero
strain. In the 3D octet, the affine and relaxed energies agree exactly.

These results cover discrete linear axial springs at periodic wavevector
zero. They establish no bounds on finite-wavevector stability, bending,
failure loads or measured material properties.

## Two ways to compute the same tensor

Pin one node to remove translations. For bar vector $\ell$, the internal
row acts by $\ell\cdot(u_j-u_i)$. The strain row contains $\ell_i^2$ followed
by $\ell_i\ell_j$ for $i<j$ in engineering shear order. Set
$S_{bb}=k_b/\|\ell_b\|^2$, where $k_b$ is the axial spring stiffness
($EA/L$ in the parent calculation). This keeps the entries rational.

Form $K_{ij}=B_i^T S B_j$ and solve $K_{uu}U=-K_{ue}$. With cell measure
$V$ and $R=B_e+B_uU$, the certificate compares

$$C_A=R^T S R/V,\qquad C_B=(K_{ee}+K_{ue}^T U)/V.$$

The difference vanishes by equilibrium. The stiffness drop
$D=K_{ee}/V-C_B=U^T K_{uu} U/V$ is positive semidefinite.
Inertia counts positive, negative and zero directions, in that order.

| Cell | Internal rank | Inertia of $C_A$ | Inertia of $D$ |
| --- | --- | --- | --- |
| Cross-braced square | 4/4 | (3,0,0) | (3,0,0) |
| Kagome-type tri-bar, $k_d=0$ | 3/4 | (3,0,0) | (0,0,3) |
| Tri-bar, $k_d=1$ or $1/1000$ | 4/4 | (3,0,0) | (1,0,2) |
| 3D octet | 9/9 | (6,0,0) | (0,0,6) |
| Stiff/soft cell | 2/2 | (1,0,2) | (1,0,2) |

The square uses axial stiffnesses 1 and 2 on opposite half-spans of
each axis. Its drop has determinant $1/1152$. Two changes of internal
coordinates with determinants $+1$ and $-1$ leave the tensor unchanged
when both $K_{uu}$ and $K_{ue}$ transform together.

Full internal rank gives `FULL_RANK_SCHUR`. The unbraced tri-bar has a
`COMPATIBLE_FLOPPY_MODE` with vector $(2,1,2,-1)$. Every null vector
annihilates the coupling on the left, so setting free coordinates to zero
selects one equilibrium without changing the energy. Positive spring weights
guarantee this compatibility. A deliberately inconsistent block pair exercises
`INCOMPATIBLE_MECHANISM` separately.

## Where binary64 loses a pivot

One diagonal spring of stiffness $2^{55}$ and two unit springs along the
other diagonal give $K_{uu}$ with diagonal $2^{54}+1$ and off-diagonal
$2^{54}-1$. Its determinant is $2^{56}$. Rounding those four entries to
nearest, ties to even, makes them all $2^{54}$. The second Gauss pivot
is then zero. This example isolates input rounding before elimination.
The certificate uses integer rounding and the tests repeat the pivot
calculation in native binary64.

## Reproduction

Run from this directory with Python 3 and a C11 compiler supporting
`__int128`, checked arithmetic builtins and address and undefined behavior
sanitizers. The C implementation is sized for these fixed cells.

```sh
python3 -I -B schur_relaxation.py --out SCHUR_RELAXATION_CERT.json
sha256sum -c SHA256SUMS
python3 -I -B test_schur_relaxation.py
```

Omitting `--out` writes the certificate to standard output. The suite compares
five byte streams, checks all principal minors of the relaxed tensor and the
drop, and runs 16 source mutations against the mathematical tests with
optimization enabled.
