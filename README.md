# Gibbs Measures for the Hard-Hexagon Model at All Activities

Qian Peng and Peiwei Wu · v3.1.0 · December 29, 2026  
Correspondence to Qian Peng at [qianpeng@student.unimelb.edu.au](mailto:qianpeng@student.unimelb.edu.au).

[Article](main.pdf) · [LaTeX source](main.tex) · [Finite checks](verify.py) · [Citation](CITATION.cff)

The [previous release](https://doi.org/10.5281/zenodo.25763078) appeared under the title *Exact Critical Fugacity and Phase Transition for the Hard-Hexagon Model*. The present article gives an analytic proof of critical uniqueness and studies the geometry of two independent samples. A subsequent companion preprint ([doi:10.5281/zenodo.25765768](https://doi.org/10.5281/zenodo.25765768)) treats the critical torus partition function in the same alternating-transfer normalization and derives the matching gap limit along widths divisible by $6$.

## Gibbs measures and boundary conditions

The hard-hexagon model is the nearest-neighbor hard-core gas on the triangular lattice. Theorem A classifies its Gibbs measures at every finite activity $z\ge0$. Write $z_c=(11+5\sqrt5)/2$.

- At zero activity only the empty configuration occurs. For $0<z<z_c$ there is a unique law with exponential correlation decay. In any finite region a single coupling controls disagreement at all sites exponentially in their distance to the whole complement. Theorem 10 also treats slowly varying subcritical activities.
- At $z_c$ the unique law has density $(5-\sqrt5)/10$. The three-color pressure is differentiable there, and the influence of arbitrary legal exteriors tends uniformly to zero on each fixed window. For a finite linear combination of occupations the oscillation is $o(R^{-2/15})$ exactly when the coefficient sums on the three colors agree (Theorem 19). For one site the scaled oscillation has positive limsup. A matching upper bound remains open.
- For $z>z_c$ every law is a unique mixture of three color-ordered extreme laws. Theorem A gives the Rogers–Ramanujan product for their density contrast $M(z)$ and its exponent $1/9$ as $z$ decreases to $z_c$.

## Independent samples

Theorem B bounds the total variation on a window by its probability of meeting an infinite disagreement component. Long simple disagreement paths from a fixed site use each contact label with positive linear frequency. At any positive finite activity there is almost surely at most one infinite component. When present it has one end and its convex hull is the plane. For distinct extreme laws it exists almost surely.

For every $0<z\le z_c$, in two independent samples from $\mu_z$ the monochromatic occupied clusters at spacing $\sqrt3$ are finite. The even and odd connection probabilities both tend to $\tau_z^2/2$, where $\tau_z$ is the probability that the origin belongs to an infinite disagreement component. At criticality, whether $\tau_{z_c}=0$ remains open.

## Reproduction

Run the following commands in this directory before rebuilding the article.

~~~sh
shasum -a 256 -c SHA256SUMS.txt
OMP_NUM_THREADS=1 python3 -I -B verify.py
OMP_NUM_THREADS=1 python3 -I -B -O verify.py
~~~

Python 3.8 or later suffices, with only the standard library. Both runs execute the same 20 suites and exit with status zero. Their output is byte-for-byte identical, with 35 PASS lines ending in `PASS  All finite checks completed`.

Section 13.3 gives the integer coefficient calculation for the two product identities through degree 432 inclusive. It enters the ordered densities and the quantitative conclusions using their contrast. The three-row identity in Section 21 separates the ordered states analytically. The phase count, critical uniqueness, strip estimates and infinite-volume arguments are proved in the article. The other suites are finite examples, described in Section 27, including the critical transfers, contour algebra and path geometry in Section 27.6.

Rebuild the PDF using Tectonic. The bibliography is included in the source.

~~~sh
tectonic -X compile --keep-logs main.tex
~~~

The manifest covers the distributed PDF, TeX source, Python script, README and citation file. A rebuild may change the PDF timestamp and checksum.

The article and accompanying materials are licensed under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/).
