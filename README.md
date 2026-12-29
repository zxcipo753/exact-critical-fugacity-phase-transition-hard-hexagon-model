# Gibbs Measures for the Hard-Hexagon Model at All Activities

Qian Peng and Peiwei Wu · v3.1.1 · December 29, 2026  
Correspondence to Qian Peng at [qianpeng@student.unimelb.edu.au](mailto:qianpeng@student.unimelb.edu.au).

[Article](main.pdf) · [LaTeX source](main.tex) · [Finite checks](verify.py) · [Citation](CITATION.cff)

The [Zenodo record for this work](https://doi.org/10.5281/zenodo.25760563) collects the published versions. The article gives an analytic proof of critical uniqueness and studies the geometry of two independent samples. A companion preprint ([doi:10.5281/zenodo.25765768](https://doi.org/10.5281/zenodo.25765768)) treats the critical torus partition function in the same alternating-transfer normalization and derives the matching gap limit along widths divisible by $6$.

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

To rebuild the PDF with Tectonic and a populated cache, run the following command. The bibliography is included in the source.

~~~sh
SOURCE_DATE_EPOCH=1798502400 tectonic --only-cached -Z deterministic-mode main.tex
~~~

`SHA256SUMS.txt` covers `CITATION.cff`, `README.md`, `main.pdf`, `main.tex` and `verify.py`. It excludes `.zenodo.json` and the separately distributed Lean archive.

## Lean 4 verification

The companion archive `HardHex-lean4-stage1-v311.tar.gz` contains a partial Stage 1 formalization. Its 13 modules include the import module. The 167 export roots include 96 named theorems. `HardHex.classification_zero` proves both directions of Theorem A(0) for measures on the full lattice. The other results include finite Gibbs kernels, replica switching, transfer identities, product formulas and local critical gates. No numbered result is formalized in full. The positive-activity classification, the critical spectral estimates, the density asymptotics and the percolation theorems remain outside Lean.

Place the archive next to `main.tex`, then extract it into an empty directory and run the checks there.

~~~sh
mkdir -p HardHex-stage1
tar -xzf HardHex-lean4-stage1-v311.tar.gz -C HardHex-stage1
cd HardHex-stage1
python3 -I -B check_bundle.py
python3 -I -B scope_check.py ../main.tex
~~~

The first script checks the files, recorded reports and both exports. The second checks the manuscript, statement blocks and logged declaration types against their recorded hashes. Neither command replays a proof kernel. The archive's `SCOPE.md` lists the outstanding steps for each result.

## Author contributions and use of AI

Qian Peng and Peiwei Wu conceived the research program, shaped the mathematical framework and proof strategy, reviewed and revised the manuscript and the Lean 4 formalization scope, and take responsibility for the content of the paper. AI assistants (Antigravity and Codex) contributed to proof exploration, Lean 4 formalization, verification scripting, and manuscript drafting.

The article and accompanying materials are licensed under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/).
