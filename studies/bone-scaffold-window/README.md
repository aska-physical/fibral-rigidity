# Study: bone-scaffold stiffness window for the tie-braced F3+ lattice

- **Evidence class:** `MODEL` / `CHECKER`. Exact rational arithmetic (`fractions.Fraction`, `math.isqrt`). No floats on any trust path. No bare `assert`. Every check raises through `require`, which `python3 -O` does not remove. Not a bench measurement.
- **Scope:** add-only. No edits to `verify.py`, `PROOF.md` or `results/certificate.json`.

## Question

Can the repository's isotropic tie-braced F3+ lattice help design a 3D-printed bone scaffold? Specifically: at what porosity does it reach the modulus of trabecular or cortical bone, for three solids, and how does that compare with an ordinary bending-dominated foam of the same solid?

## What was computed

For each solid (ABS-M30i, MED610 at both ends of its printed range, Ti-6Al-4V) and each bone band:

1. **F3+ lattice.** `E = c * rho * Es` with `c = 0.12805` (README line 25, PROOF line 73). `c` is a numerical value found by bisection in `verify.py`, not a closed form. The decimal is used as an exact rational and is labelled an approximation. A check shows the certificate's 9-digit value (0.128051509) differs from it by about 1.2e-5 relative, so all lattice edges move by less than 0.002 percent.
2. **Bending-dominated open-cell foam.** `E = C * rho^2 * Es` with `C = 1` (Gibson and Ashby, *Cellular Solids*, 2nd ed., 1997). The book text was not re-read here. The law and `C = 1` come from the task brief.
3. **Voigt bound.** `E <= (1 - porosity) * Es`. A band is flagged if even this bound cannot reach it.
4. **Regime flag.** Every result with `rho > 0.10` is labelled outside the model's stated thin-strut regime (README open track 1: joint overlap matters above 0.10). Results are split into an in-regime part and an outside-regime part and both are kept. Here `rho = 1 - porosity`. The foam law is flagged on the same 0.10 line so the two laws are compared on equal terms.
5. **H2 bound check** on JOSR 2017 Table 4 (see below).

All windows are solved in `rho^2` so every comparison is exact. Edges are printed as `p/q` or `sqrt(p/q)` and also as 6-decimal bounds, rounded outward.

## Sourced inputs (`inputs.json`, sha256 recorded in the script)

| Value | Printed as | Source |
|---|---|---|
| ABS-M30i solid, 2400 MPa | Tensile Modulus (Type 1, 0.125 in, 0.2 in/min) ASTM D638: 2,400 MPa (350,000 psi) | Stratasys ABS-M30i data sheet `mds_fdm_absm30i_0621a.pdf` (read, 2 pages). Same value on a one-page 3DP spec sheet. Typical value, not for design. |
| MED610 solid, 2000 to 3000 MPa | Modulus of Elasticity D-638-04: 2,000 - 3,000 MPa | Stratasys MED610 data sheet `mds_pj_med610_0524a.pdf` (read, 2 pages). Both ends run. |
| Ti-6Al-4V solid, 113800 MPa | `Es_GPa` 113.8 | `data/carbon_fibers.json` in this repo. The primary datasheet behind it was not read. |
| Trabecular band, 10 to 3000 MPa | "Typically, the modulus of human trabecular bone ranges between 10 and 3,000 MPa" | Morgan, Unnikrishnan, Hussein, Annu Rev Biomed Eng 2018;20:119-143, doi 10.1146/annurev-bioeng-062117-121139. Author manuscript, Section 2.2.2, page 7. |
| Cortical band, 14000 to 21800 MPa | Table 1, human femoral cortical, longitudinal, elastic modulus 17,900 +/- 3,900 MPa (also 18,160 +/- 1,880) | Same review, manuscript page 30. The band is mean minus and plus one SD of one sample, not a population range. |

Source file hashes as read are in `inputs.json`. Datasheet values are typical values and printed parts vary with build orientation.

## Results

Porosity windows where the modelled modulus lies inside the band. "Open at 0" means the window runs to a fully solid part because the model never exceeds the band there. Decimals are outward-rounded at 6 places. Exact forms are in the certificate.

| Solid (Es MPa) | Band | Law | Voigt | Porosity window (all) | Part with rho <= 0.10 | Label |
|---|---|---|---|---|---|---|
| ABS_M30i (2400) | trabecular | F3+ lattice | PARTLY_REACHABLE | 0.000000 to 0.967461 (open at 0) | 0.900000 to 0.967461 | SPLIT |
| ABS_M30i (2400) | trabecular | foam | PARTLY_REACHABLE | 0.000000 to 0.935451 (open at 0) | 0.900000 to 0.935451 | SPLIT |
| ABS_M30i (2400) | cortical | F3+ lattice | UNREACHABLE | none | none | EMPTY |
| ABS_M30i (2400) | cortical | foam | UNREACHABLE | none | none | EMPTY |
| MED610_low (2000) | trabecular | F3+ lattice | PARTLY_REACHABLE | 0.000000 to 0.960953 (open at 0) | 0.900000 to 0.960953 | SPLIT |
| MED610_low (2000) | trabecular | foam | PARTLY_REACHABLE | 0.000000 to 0.929290 (open at 0) | 0.900000 to 0.929290 | SPLIT |
| MED610_low (2000) | cortical | both | UNREACHABLE | none | none | EMPTY |
| MED610_high (3000) | trabecular | F3+ lattice | PARTLY_REACHABLE | 0.000000 to 0.973969 (open at 0) | 0.900000 to 0.973969 | SPLIT |
| MED610_high (3000) | trabecular | foam | PARTLY_REACHABLE | 0.000000 to 0.942265 (open at 0) | 0.900000 to 0.942265 | SPLIT |
| MED610_high (3000) | cortical | both | UNREACHABLE | none | none | EMPTY |
| Ti_6Al_4V (113800) | trabecular | F3+ lattice | REACHABLE | 0.794126 to 0.999314 | 0.900000 to 0.999314 | SPLIT |
| Ti_6Al_4V (113800) | trabecular | foam | REACHABLE | 0.837636 to 0.990626 | 0.900000 to 0.990626 | SPLIT |
| Ti_6Al_4V (113800) | cortical | F3+ lattice | REACHABLE | 0.000000 to 0.039260 (open at 0) | none | OUTSIDE_REGIME |
| Ti_6Al_4V (113800) | cortical | foam | REACHABLE | 0.562319 to 0.649254 | none | OUTSIDE_REGIME |

What the table says:

- **No polymer reaches cortical bone.** ABS-M30i and MED610 have a solid modulus (2000 to 3000 MPa) below the lower cortical edge (14000 MPa), so the Voigt bound alone empties those windows, whatever the geometry.
- **Polymer scaffolds reach trabecular bone only at the low end.** The F3+ lattice in ABS tops out at `c * Es` = about 307 MPa, so the upper part of the 10 to 3000 MPa trabecular band is out of reach for any porosity.
- **The lattice does not always beat the foam.** At equal modulus the lattice needs a lower solid fraction (higher porosity) than the foam only when `E/Es < c^2`, about 0.0164. That is 39.35 MPa for ABS-M30i, 32.79 MPa for MED610 at 2000 MPa, 49.19 MPa for MED610 at 3000 MPa and 1865.96 MPa for Ti-6Al-4V (exact values are in the certificate). Above that modulus the foam law with `C = 1` asks for less material.
  The lattice advantage lives at `rho < c = 0.128`, which lies almost on top of the 0.10 regime edge. So H1 holds only as a thin-strut, low-modulus statement: for ABS the in-regime lattice window is porosity 0.90 to 0.967 against 0.90 to 0.935 for the foam, and that is where the modulus is a few tens of MPa.
- **The foam coefficient is generous.** `C = 1` is the textbook upper value. Real printed networks usually sit below it, which would favour the lattice somewhat. That was not computed.
- **Titanium cortical rows are not design results.** The lattice window is a nearly solid part (porosity under 4 percent). The foam window (porosity 56 to 65 percent) sits at `rho` 0.35 to 0.44, far outside the regime where the foam law is trustworthy.

## Validity limits

- Pin-jointed, thin-strut, small-strain homogenization (`PROOF.md` line 83). Printed joints are bonded and overlap. The repo lists this as open track 1.
- Every row with `rho > 0.10` is outside the stated regime. All rows in the table above carry that label either wholly (`OUTSIDE_REGIME`) or in the outside-regime part of a `SPLIT` row. For polymers the in-regime part is porosity 0.90 to about 0.97, which is the region where printing resolution, not the model, becomes the limit.
- The bare F3 cell has zero shear stiffness and needs the ties. The coefficient `c` is for the isotropic tied cell.
- Bone bands are typical human values. The published scaffolds copy rat bone. This is a design question for a next scaffold, not a model of the published printed parts.
- Solid moduli are typical datasheet values for XY prints. FDM parts are anisotropic.

## H2: Voigt check on JOSR 2017 Table 4

Reported compressive modulus (ABS, trabecular scaffold, axis 2): 169.46 MPa unseeded, 860.02 MPa for cells + G6P + AA + CRFP, a ratio of 43001/8473 (about 5.08).

**Verdict: `NOT_SHOWN`.** The Voigt bound `E <= (1 - porosity) * Es` with `Es = 2400` MPa allows 860.02 MPa for any porosity up to 76999/120000 (about 0.641658). The paper does not state the scaffold porosity. At the 50 percent design porosity of the same group's 2021 cylinders (context only, a different scaffold), the cap is 1200 MPa, above 860.02. A Voigt bound also cannot see a layer that joins struts and changes how the network carries load.

So bounds alone neither support nor exclude the reported rise. This is a limit of bounds, not a statement about the measurement.

## Prior art

Stretch-dominated metallic implant lattices (octet, diamond and similar titanium lattices) are well studied for matching bone stiffness. Prior-art label: **N0**. No full text was read in this study showing anything beyond that. The F3+ cell's own lattice results are in `PROOF.md` and are not claimed as new here.

## Labels per claim

| Claim | Label |
|---|---|
| The window arithmetic given the stated laws, inputs and `c = 0.12805` | `VERIFIED` (exact, with 11 must-fail controls and 13 mutation catches) |
| Voigt upper bound `E <= (1 - porosity) * Es` | `KNOWN` |
| `E_iso = 0.12805 rho Es` for F3+ | `VERIFIED` upstream by `verify.py`; used here as an approximation |
| Foam `E/Es = C rho^2`, `C = 1` | `KNOWN` (Gibson and Ashby), not re-read |
| Lattice needs lower `rho` than foam exactly when `E/Es < c^2` | `PROVEN` (one line of algebra, given the two laws) |
| H2 cannot be settled by bounds | `VERIFIED` as arithmetic. Verdict `NOT_SHOWN` |
| A tie-braced F3+ scaffold would work as a printed bone scaffold | `CONJECTURE` |
| Novelty of stretch-dominated scaffold lattices | `N0` |

## Source papers for the scaffold data

- Helguero CG, Mustahsan VM, et al. J Orthop Surg Res 2017;12:195. doi:10.1186/s13018-017-0700-2
- Mustahsan VM, et al. Bioengineering 2021;8(12):199. doi:10.3390/bioengineering8120199
- JCTR 2023. doi:10.18053/jctres.09.202306.23-00097

## Reproduce and verify

```bash
cd studies/bone-scaffold-window
for flags in "-I -B" "-I -O -B" "-I -B -W error"; do
  python3 $flags scaffold_window.py
  python3 $flags test_scaffold_window_r5.py
done
python3 -I -B scaffold_window.py --write   # only to regenerate the certificate
```

The certificate `scaffold_window_certificate.json` holds no floats. Rationals are `p/q` strings. Decimals are fixed at 6 places, rounded outward. It carries the sha256 of `inputs.json`, a payload hash, a certificate hash and the outcome of each must-fail control.

## Must-fail controls

Each is run by the script and again by the tests: a planted modulus above the Voigt bound. Porosity of 0, 1, below 0 and above 1. A float in a Fraction path. A bool as a rational. Stretch and bending laws swapped. Tampered `inputs.json`. A JSON float literal; `c > 1`. A relabelled regime flag. A porosity the Voigt bound contradicts in the H2 check. An upgraded H2 verdict.
