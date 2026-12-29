# Exact Critical Fugacity and Phase Transition for the Hard-Hexagon Model

Qian Peng and Peiwei Wu · December 29, 2026  
Corresponding author [Qian Peng](mailto:qianpeng@student.unimelb.edu.au)

[Manuscript](main.pdf) · [LaTeX source](main.tex) · [Verification script](verify.py) · [Citation](CITATION.cff)

The hard-hexagon model is the nearest-neighbor hard-core gas on the triangular lattice. Write $\mathcal G(z)$ for the set of infinite-volume Dobrushin–Lanford–Ruelle (DLR) Gibbs measures at fugacity $z$. Its threshold for nonuniqueness is

$$
z_c=\inf\{z\ge 0:|\mathcal G(z)|>1\}=\frac{11+5\sqrt5}{2}.
$$

- **Below the threshold** ($0\le z<z_c$), the DLR measure is unique and local covariances decay exponentially. In a square of radius $R$, changing the admissible exterior changes the joint law in the central square of radius $\lfloor R/4\rfloor$ by at most $C(z)e^{-c(z)R}$ in total variation.
- **At the threshold** ($z=z_c$), every DLR measure is invariant under the index-three sublattice $\mathcal L=\{(i,j)\in\mathbb Z^2:i-j\equiv0\pmod3\}$. Uniqueness remains open.
- **Above the threshold** (every finite $z>z_c$), every DLR measure is a unique mixture of the states $\mu_0,\mu_1,\mu_2$. These are the only extreme points. There are no nonperiodic extremal measures.

## How the classification works

Theorems 8 and 9 construct the three phases and classify periodic measures. Theorem 11 proves that every Gibbs measure at or above the threshold has the two periods $(1,1)$ and $(-1,2)$. They generate $\mathcal L$. Above the threshold this gives

$$
\mathcal G(z)=\operatorname{conv}\{\mu_0,\mu_1,\mu_2\},
\qquad
\operatorname{Ext}\mathcal G(z)=\{\mu_0,\mu_1,\mu_2\}.
$$

In $\mu_j$ a site has occupation probability $A$ on color $j$ and $B$ on either other color. Thus a site $v_j$ of color $j$ determines the mixture weight $p_j=(\mu(N_{v_j})-B)/(A-B)$. Section 14 gives the separate densities. In the Rogers–Ramanujan parameter $x$ of the main theorem, Baxter's order parameter satisfies

$$
A-B=\frac{Q(x)Q(x^5)}{Q(x^3)^2}
\sim \frac{3}{\sqrt5}\left(\frac{z-z_c}{5\sqrt5\,z_c}\right)^{1/9}
\quad(z\downarrow z_c),\qquad Q(x)=\prod_{n\ge1}(1-x^n).
$$

Theorem 14 gives a second proof of the periods. For $z\ge z_c$, the laws of a fixed central window and its translate by a fixed $d\in\mathcal L$ differ by $O(R^{-1/2})$ in total variation, uniformly in the exterior at radius $R$. Both windows are observed in the same box with the same exterior.

## Reproducing the checks

Check the distributed files before rebuilding the PDF. From this directory run

~~~sh
shasum -a 256 -c SHA256SUMS.txt
python3 -B -W error verify.py
~~~

The script uses only the Python 3.8 or later standard library. A successful run exits with status zero and ends with `PASS  All finite checks`.

| Manuscript | Scope of the computation |
| --- | --- |
| §13.3 | Exact integer coefficients of both differences in (52), degrees 0 through 432. The analytic vanishing-order bound proves this cutoff suffices. |
| §20.1 | Transfer identities, the local derivative, rotated traces and open sweeps at specified parameters. Spectral bounds cover widths 3 through 12, with sector tests at 3, 6, 9 and 12. |
| §20.2 | Radius-3 contour enumeration and independent row polynomials, then radius-6 center occupation bounds with each perfect exterior. |
| §§20.3–20.4 | First discrepancies between exact torus series and the pressure products at periods 3, 6 and 9. Directed bounds at both signs of the nome, including $0<z-z_c<10^{-28}$ at $x=9/10$. |
| §20.5 | Column traces, changes of basis, both strip orientations, polynomial row removal, square annuli and endpoint bins. Enumeration of the free $5\times5$ square checks ring probabilities, prediction errors and conditional variances. |

Only the coefficient computation in §13.3 enters the proof. The remaining checks concern finite examples. The uniform estimates, analytic continuation, entropy arguments and infinite-volume classification are proved in the paper.

## Building the paper

Run `tectonic main.tex` with [Tectonic](https://tectonic-typesetting.github.io/). The bibliography is included in the source. The checksum manifest covers the distributed source, PDF, script, README and citation file. A rebuilt PDF can have a different checksum because of its creation timestamp.
