# A compressive mode between grid points

Increasing the period of a Bloch calculation from 8 to 16 lowers the sampled minimum by a factor of 45 in the first load below. Doubling it again leaves the minimum unchanged. Both calculations miss a negative transverse eigenvalue whose sign can be checked by integer arithmetic.

## MODEL · Loads and units

Use one pin per unit cube of the simple cubic lattice. Each row specifies an unoriented orbit from the origin to the integer vector $d$. Opposite bars exert opposite forces at every joint. The cell vectors are held fixed, with macroscopic reactions allowed. Set $L=|d|$, $h=E_1A/L$ and $q=N/L$, where $N$ is the initial axial force (tension positive). The local force law at extension $u$ is $N+hu$. Differentiating the force vector gives

$$
H_d=hP_d+q(I-P_d),\qquad P_d=dd^T/L^2,\qquad
D(k)=2\sum_d(1-\cos(k\cdot d))H_d .
$$

The second term in $H_d$ is geometric stiffness. The scalar factor in $D$ is the squared modulus of the Bloch difference. A single site suffices to miss an instability, so this example has just three branches, all acoustic.

| $d$ | Reflected cell $(h,q)$ | Skew cell $(h,q)$ |
| --- | --- | --- |
| $(1,0,0)$ | $(2048,55/36-e)$ | $(2048,55/36-e)$ |
| $(0,1,0)$ | $(2048,2)$ | absent |
| $(0,0,1)$ | $(2048,1)$ | $(32768,32)$ |
| $(2,\pm1,0)$ | $(2048,-5/12)$ each | positive sign only, $(2048,-5/6)$ |
| $(3,\pm1,0)$ | $(2048,1/8)$ each | positive sign only, $(2048,1/4)$ |
| $(0,1,1)$ | absent | $(32768,32)$ |

The reflected cell treats interior crossings as independent. The skew cell removes those crossings. Every pair of its directions has $2\times2$ minors with gcd one, checked in [test_zone.py](test_zone.py). If two segments meet modulo the lattice, their two parameters solve an integer right-hand side. Cramer's rule makes each parameter times every minor integral, hence both parameters integral. Each direction is primitive, so parallel copies have disjoint interiors as well. This argument concerns centrelines.

**MODEL · Compression.** To realise either table at $\bar\rho=1/20$, take $S=\sum hL^2$ and $A=hL/(20S)$. Multiply both $h,q$ and every quoted stiffness by $E_1/(20S)$ in unit length coordinates. For K13D2U in the [repository model](../../PROOF.md#4-shear-bracing-verified-buckling-envelope-and-specific-rigidity-limits), $E_1=562400$ MPa. The compressed members have $L=\sqrt5$ and $A=L/660$ or $L/1280$, respectively. The stresses $E_1|q|/h$ are below 115 and 229 MPa. At $\eta=19/20$, the pinned Euler stress exceeds 350 MPa even with $\pi>3$, $L<3$ and the smaller area. The shell estimate also exceeds 350 MPa since $R/t=39/2$, $\gamma>1-(901/1000)(5/16)$ by $\exp(-x)\ge1-x$, and the orthotropic Poisson correction increases the estimate. The assumed 350 MPa kink limit thus allows both initial states at the member level. The global test concerns the stability of that equilibrium. It excludes finite tube clearance, joints, bending and material damage.

## PROVEN · The transverse mode

Write $x,y,z$ for the three cosines, $T_j(x)=\cos(jk_x)$ and $f=\sum_d q(1-\cos(k\cdot d))$. Since $h\ge q$, $D/2\succeq fI$. Reflection cancels the sine terms and gives

$$
f=(1-x)((x-1/3)^2-e)+(1-y)(2-5T_2(x)/6+T_3(x)/4)+(1-z).
$$

[zone.py](zone.py) verifies the reflection pairs, axial remainders and identity by exact interpolation at $4\times2\times2$ points for degree at most $(3,1,1)$. The vertical polarisation decouples, with $D_{zz}/2=f+2047(1-z)$. On the $x$ axis both cells have the same vertical eigenvalue. Thus $e=0$ gives an additional zero at $x=1/3$, while $e>0$ makes $|x-1/3|<\sqrt e$ unstable on this axis.

At $k_*=(2\arctan(7/10),0,0)$ the first phase is $(51/149,140/149)$. Both loads below have inertia $(n_+,n_-,n_0)=(2,1,0)$ in **both** cells. The reflected cell has $D_{zz}<0$ throughout $17/50\le x\le69/200$, $1-2^{-24}\le y,z\le1$, by interval evaluation of the displayed identity.

| $e$ | Exact $D_{zz}(k_*)$ | $8^3$ | $16^3$ | $32^3$ |
| --- | --- | ---: | ---: | ---: |
| $1/1024$ | $-8987825/7621514496$ | 0.08126617 | 0.00180117 | 0.00180117 |
| $1/2048$ | $-8185009/15243028992$ | 0.08155220 | 0.00240402 | 0.00240402 |

**VERIFIED · Grid columns.** Direct floating eigensolves on $2\pi\{0,\ldots,n-1\}^3/n$ modulo $2\pi$ give these minima for either cell after removing the three translations at $\Gamma$.

**PROVEN · Why every sample passes.** The smaller grids are subsets of the largest. The adjacent cosines bracketing $1/3$ are $\cos(7\pi/16)<1/4$ and $\cos(3\pi/8)>3/8$ by half angles. Hence $(x-1/3)^2-e\ge7/9216$. The coefficient of $1-y$ is at least $11/12$. A nonzero grid component has $1-\cos k_j\ge1/128$ by concavity of sine on $[0,\pi/2]$. Thus the reflected grid has $D\succeq(7/589824)I$.

For the skew cell, put $X=1-x$, $Y=1-y$. The two tilted and vertical terms together contribute at least $16Y$ to $f$ by the squared triangle inequality on the unit circle. Expanding the other cosines gives

$$
f\ge X((x-1/3)^2-e)+(179/12)Y+
\sin k_y\,(-5\sin(2k_x)/6+\sin(3k_x)/4).
$$

At nonzero sampled $k_y$, $y\le\cos(\pi/16)<63/64$, so $|\sin k_y|<12Y$. The sine term costs at most $13Y$, leaving a positive coefficient. At $X=Y=0$ the two vertical contributions are exactly $64(1-z)$. This proves the same grid floor. A continuous stable skew control is $e=-1/2$, since $|\sin(jk_x)|\le j|\sin k_x|$ bounds the cost by $2(29/12)\sqrt{XY}$ and $179/24>(29/12)^2$.

## CHECKER · Continuous coverage

**PROVEN · Acoustic neighbourhood.** With no internal site, the exact homogenised tangent on displacement gradients is
$C_{ipjr}=\sum_d(H_d)_{ij}d_p d_r$. Contraction with $n_p n_r$ gives the acoustic tensor. Inertia checks $C-aI_9\succ0$ for $a=2/5$ in the reflected cell and $a=1/3$ in the skew examples. Taylor's theorem bounds $|2(1-\cos u)-u^2|\le u^4/12$. If all cosines exceed or equal $1-2^{-22}$, then $|k|^2\le 5\sum(1-\cos k_j)\le15\cdot2^{-22}$ by the sine chord inequality and $\pi^2<10$. Therefore

$$
D(k)\succeq |k|^2 I\left(a-15\cdot2^{-22}\sum_d\max(h,|q|) L^4/12\right).
$$

The parentheses equal $10059/40960$ and $2551/12288$, respectively. Even the unstable loads pass this neighbourhood test. For the reflected control $e=-1/1024$, splitting each cosine at the same threshold leaves seven closed exterior boxes. Interval squares and $-1\le T_j\le1$ certify $D\succeq2^{-31} I$ there, completing the continuous proof.

**CHECKER · Independent interval test.** For any finite list of these Bravais bars, `box_inertias` multiplies interval phase pairs with exact rational endpoints. A symmetric interval matrix with midpoint $B$ and radius matrix $R$ lies between $B\pm\operatorname{diag}(R\mathbf1)$ by $2|u_i u_j|\le u_i^2+u_j^2$. Symmetric elimination counts inertia by scalar pivots, or by a two-dimensional exchange block when all remaining diagonals vanish. Equal counts at both bounds certify the same counts throughout. For both unstable loads and both cells, rectangles of half-width $2^{-30}$ around each sine and cosine of $k_*$ certify $(2,1,0)$ without reflection identities. Unresolved bounds give no stability verdict. The general interval test is sufficient, and the seven-box coverage proof uses the specific reflected factorisation.
