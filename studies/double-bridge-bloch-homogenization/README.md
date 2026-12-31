# Double bridges, optical stiffness and a missed buckling mode

An octahedron can have positive macroscopic shear while its joints still admit three free rotations at zero wavevector. Reflecting a pair of bridges across each axial connection removes those rotations. It also puts so much material into the skew members that even arbitrary grading of the three bar families leaves the weaker cubic shear below $\bar\rho E_1/21$.

**PROVEN · Matched volume.** There are two ways past that obstruction in the [design family](MATERIALS.md). Keep the twelve pore chords and use a second tow area, or keep every area equal and add a central pin with six spokes. The table gives strict lower bounds on the relative gains over the equal-area six-tie cell at $t=2-\sqrt2$. Both designs are isotropic, have rank six and zero axial–shear coupling, and also beat the single bridge at that same reference geometry.

| Design | Bulk | Hill shear | First-member pressure | All-phase $\lambda_4$ floor |
|---|---:|---:|---:|---:|
| 51 bars, two areas | 10.4% | 1.3% | 31.7% | $47285/538096$ |
| 57 bars, one area | 8.4% | 14.9% | 15.0% | $37/1000$ |

**MODEL.** The comparison fixes $\bar\rho=1/20$ and uses the [repository's K13D2U assumptions](../../data/carbon_fibers.json). Pressure means the first Euler, kink-band or knocked-down shell limit reached during hydrostatic compression. The pins, crossing bars and first-order volumes are idealisations. Finite joint geometry, tube clearance and collective loss of stability can change a physical rating. The [two-site reference](STAR.md) attains the simultaneous specific bounds $K/(\bar\rho E_1)=1/9$ and $G/(\bar\rho E_1)=1/15$ with two areas.

**PROVEN · All wavevectors.** The [optical calculation](OPTICAL.md) measures the fourth eigenvalue in internal spring units at zero prestress. It uses the upper endpoint of the octahedron spectrum to control internal relaxation at every Bloch phase. A positive floor still allows branches three and four to meet. They do at $X$ in the two-site reference.

**PROVEN / VERIFIED · Prestress.** In [two separate equilibrated lattices](ZONE.md), all nonzero points of the $8^3$, $16^3$ and $32^3$ grids pass. The last two grids even agree on the sampled minimum. At $k=(2\arctan(7/10),0,0)$ the exact transverse stiffness is $-8987825/7621514496$. The checker certifies an open unstable region, and covers the entire zone for a nearby stable load with an acoustic Taylor bound and seven rational boxes. These loads exercise the stability test independently of the hydrostatic comparisons above.

## Reproduction

**CHECKER.** From this directory, use Python 3.12 or later with NumPy and SymPy, and a C11 compiler with ASan and UBSan. The shell script runs all tests under isolated, optimised and warnings-as-errors Python. Each run builds both C configurations in a temporary directory. No network access is required once dependencies are installed.

```sh
./check.sh
python3 -I -B optical.py
python3 -I -B zone.py
```

The exact calculations use rational arithmetic, algebraic elimination and rational enclosures. The equality defining an isotropic design is imposed at a root inside a proved bracket. In particular, the decimal endpoints and the rational input coordinates do not make every continuum bar length rational. NumPy supplies independent grid comparisons. The tests reject changed prestress coefficients, a missing bridge plane, failed acoustic bounds and false isotropy brackets.

**VERIFIED · C11 screen.** For a standalone build only the C library and libm are needed.

```sh
tmp=$(mktemp -d)
cc -O3 -std=c11 -Wall -Wextra -Werror engine.c -lm -o "$tmp/engine"
"$tmp/engine" tensor spokes 0.677110605 1 1
"$tmp/engine" sweep
"$tmp/engine" bench
"$tmp/engine" zone
"$tmp/engine" search
```

- `tensor FAMILY t alpha beta` prints 36 entries of $C/(\bar\rho E_1)$ in row-major engineering order. Families are `none`, `half`, `double`, `extra` and `spokes`. The example takes the midpoint of the equal-area bracket.
- `sweep` returns the four nondominated rows of a 45-design double-bridge sweep in $t,\alpha,\beta$, followed by specific bulk, Hill shear and specific pressure in MPa. The finite search allows anisotropy. [Independent interval comparisons](test_engine.py) decide every dominance relation needed to recover that frontier. `bench` reports designs, CPU seconds and designs per second.
- `zone` reports grid minima, the planted point, a negative box and the stable control coefficient on $2\sum_j(1-\cos k_j)I$. `search` starts at the full cosine cube, bisects and prints six endpoints and the two bounds on $D_{zz}$. Replay them with `box xmin xmax ymin ymax zmin zmax`. The C search screens one polarisation in floating point. Python recomputes the returned enclosure over the rationals. An inconclusive search cannot certify stability.
