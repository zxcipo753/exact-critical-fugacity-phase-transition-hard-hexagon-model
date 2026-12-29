# Exact Critical Fugacity and Phase Transition for the Hard-Hexagon Model

Qian Peng and Peiwei Wu · December 29, 2026  
Corresponding author [Qian Peng](mailto:qianpeng@student.unimelb.edu.au)

[Paper](main.pdf) · [LaTeX source](main.tex) · [Verification script](verify.py) · [Citation](CITATION.cff)

The hard-hexagon model is the nearest-neighbor hard-core gas on the triangular lattice. Let $\mathcal G(z)$ denote its infinite-volume DLR Gibbs measures and set $z_c=(11+5\sqrt5)/2$.

- **Below the transition** ($0\le z<z_c$), there is one Gibbs measure. Local covariances decay exponentially. For a square of radius $R$, changing the legal exterior changes the joint law within radius $\lfloor R/4\rfloor$ by at most $C(z)e^{-c(z)R}$ in total variation.
- **At the transition** ($z=z_c$), there is one Gibbs measure. The maximal total variation distance on every fixed finite window tends to zero over all pairs of legal exteriors. The result gives no critical rate. Each site is occupied with probability $(5-\sqrt5)/10$. Each of the three color classes contributes $(5-\sqrt5)/30$ particles per vertex of the whole lattice.
- **Above the transition** (finite $z>z_c$), every Gibbs measure is a unique mixture of $\mu_0,\mu_1,\mu_2$. Each favors one color class. These are all the extremal states, so no nonperiodic extremal state occurs.

In the Rogers–Ramanujan parameter $x$ specified in the main theorem, the difference between favored and unfavored site probabilities is

$$
M(z)=\frac{Q(x)Q(x^5)}{Q(x^3)^2}
\sim \frac{3}{\sqrt5}\left(\frac{z-z_c}{5\sqrt5\,z_c}\right)^{1/9}
\quad(z\downarrow z_c),\qquad Q(x)=\prod_{n\ge1}(1-x^n).
$$

## Reproduction

Run these commands from this directory before rebuilding the PDF.

~~~sh
shasum -a 256 -c SHA256SUMS.txt
python3 verify.py
~~~

The script uses only the Python 3.8 or later standard library. It exits zero on success and ends with `PASS  All finite checks`.

- Section 13.3 uses the two integer coefficient checks through degree 432.
- Section 27.6 gives the directed bounds for the critical proof. The moment is at most 3.788. The zero exclusion covers 230,000 rectangles, of which 89,194 need the second bound. The upper bound for the Perron integral is 2212120849/10000000000. The script also checks the 18 theta multipliers, the local generator relations and the dimension factors.
- Sections 27.1–27.5 describe finite tests of row transfers, spectral bounds, contours, torus series, products and boundary comparisons. The uniform estimates and infinite-volume arguments are proved in the paper.

Rebuild with `tectonic main.tex`. The bibliography is included in the source. The manifest covers the distributed PDF, source, script, README and citation file. A rebuild can change the PDF timestamp and checksum.
