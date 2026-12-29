# Exact Critical Fugacity and Phase Transition for the Hard-Hexagon Model

Qian Peng and Peiwei Wu · December 29, 2026  
Correspondence to [Qian Peng](mailto:qianpeng@student.unimelb.edu.au)

[Read the manuscript](main.pdf) · [LaTeX source](main.tex) · [Verification script](verify.py) · [Citation](CITATION.cff)

The hard-hexagon model is the nearest-neighbor hard-core gas on the triangular lattice. Its critical fugacity is

$$
z_c=\frac{11+5\sqrt{5}}{2}.
$$

For $0\le z<z_c$ the infinite-volume DLR Gibbs measure is unique. Covariances of bounded local observables decay exponentially. In a square of radius $d$, changing the admissible exterior changes the law on the central square of radius $\lfloor d/4\rfloor$ by at most $C(z)e^{-c(z)d}$ in total variation.

For $z>z_c$ three periodic measures generate all periodic DLR measures by convex combination. Each is extremal among all DLR measures and favors one of the three sublattices. In the Rogers–Ramanujan parameter $x$ defined in the main theorem, the occupation difference satisfies

$$
A-B=\frac{Q(x)Q(x^5)}{Q(x^3)^2}>0,\qquad Q(x)=\prod_{n\ge1}(1-x^n).
$$

Section 14 gives the separate occupation probabilities and the critical asymptotic with exponent $1/9$. The theorem leaves open uniqueness at $z_c$ and the existence of nonperiodic extremal states above $z_c$.

## Reproducing the finite checks

Run these commands from the directory containing the downloaded files, before rebuilding the PDF.

```sh
shasum -a 256 -c SHA256SUMS.txt
OMP_NUM_THREADS=1 python3 -Bu -W error verify.py
```

The script uses only the Python 3.8 or later standard library. A successful run exits with status zero and ends with `PASS  All finite checks`.

| Manuscript | What the script checks |
| --- | --- |
| §13.3 | Both differences in (52) have zero coefficients in degrees 0 through 432. The analytic order bound makes this finite calculation sufficient. |
| §18.1 | Row commutation, five-step identities, the local derivative, rotated traces and both open sweeps at the specified parameters. Spectral bounds cover widths 3 through 12, with separate sector tests at 3, 6, 9 and 12. |
| §18.2 | Radius-3 contour counts and independent row polynomials, then radius-6 center occupation bounds for each of the three perfect exteriors. |
| §18.3 | The first discrepancies between exact torus series and the two pressure products for periods 3, 6 and 9. |
| §18.4 | Directed rational bounds for both signs of the nome, including $0<z-z_c<10^{-28}$ at $x=9/10$. |

The coefficient calculation in §13.3 is part of the proof. The remaining checks concern finite instances and specific parameter values. The bounds uniform in circumference and the infinite-volume DLR arguments are analytic.

## Building the paper

With [Tectonic](https://tectonic-typesetting.github.io/) installed, run

```sh
tectonic main.tex
```

The bibliography is included in the LaTeX source. The checksum manifest covers the distributed source, PDF, script, README and citation file. A local PDF build may have a different checksum because of its creation timestamp.
