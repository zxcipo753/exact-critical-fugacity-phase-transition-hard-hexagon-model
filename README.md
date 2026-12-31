# Gibbs Measures for the Hard-Hexagon Model at All Activities

Qian Peng and Peiwei Wu · December 29, 2026  
Correspondence to Qian Peng at [qianpeng@student.unimelb.edu.au](mailto:qianpeng@student.unimelb.edu.au).

[LaTeX source](main.tex) · [Finite checks](verify.py) · [Citation](CITATION.cff)

The [archived preprint and its verification materials](https://doi.org/10.5281/zenodo.25760563) give the reference text. A [companion preprint](https://doi.org/10.5281/zenodo.25765767) treats the critical torus partition function in the same alternating-transfer normalization and derives the matching gap limit along widths divisible by $6$.

## Source notes

This text sharpens the triangle estimate in Lemma 3 and extends the range of exponential decay for independent samples in Section 26. It specifies the admissible pins in Section 7, the legal row space in Section 9 and the support convention in Section 20. Section 17 records a covariance estimate for arbitrary finite supports. The proof of Corollary 15 controls successive finite differences through weighted maxima of the oscillations. The entropy estimate in Section 25 has a sharp leading constant. Theorems A and B retain their statements. The source identifies this text by the exponent $1/72$ in Lemma 3. Both the LaTeX source and the accompanying `main.pdf` in v3.2.2 (preserving the original first-release date December 29, 2026) reflect expository revisions across the prose while leaving every theorem statement and proof unchanged, with the Lean 4 companion line index refreshed accordingly.

## Gibbs measures and boundary conditions

The hard-hexagon model is the nearest-neighbor hard-core gas on the triangular lattice. Theorem A classifies its Gibbs measures at every finite activity $z\ge0$. Write $z_c=(11+5\sqrt5)/2$.

- At zero activity only the empty configuration occurs. For $0<z<z_c$ there is a unique law with exponential correlation decay. In any finite region a single coupling controls disagreement at all sites exponentially in their distance to the whole complement. Theorem 10 also treats slowly varying subcritical activities.
- At $z_c$ the unique law has density $(5-\sqrt5)/10$. The three-color pressure is differentiable there, and the influence of arbitrary legal exteriors tends uniformly to zero on each fixed window. For a finite linear combination of occupations the oscillation is $o(R^{-2/15})$ exactly when the coefficient sums on the three colors agree (Theorem 19). For one site the scaled oscillation has positive limsup. A matching upper bound remains open. Section 25 compares every unbalanced test with the single-site oscillation up to constants and a fixed shift in radius. For a zero-sum color field $b$, the pressure increment is at least a constant times $\|b\|^{15/14}$. The corresponding upper bound is conditional on $\Delta_R=O(R^{-2/15})$.
- For $z>z_c$ every law is a unique mixture of three color-ordered extreme laws. Theorem A gives the Rogers–Ramanujan product for their density contrast $M(z)$ and its exponent $1/9$ as $z$ decreases to $z_c$.

The boundary tensor estimate in Lemma 3 completes two nested six-cycles and gives the event probability to the power $1/72$.

## Independent samples

Theorem B bounds the total variation on a window by its probability of meeting an infinite disagreement component. Long simple disagreement paths from a fixed site use each contact label with positive linear frequency. At any positive finite activity there is almost surely at most one infinite component. When present it has one end and its convex hull is the plane. For distinct extreme laws it exists almost surely.

For every $0<z\le z_c$, in two independent samples from $\mu_z$ the monochromatic occupied clusters at spacing $\sqrt3$ are finite. The even and odd connection probabilities both tend to $\tau_z^2/2$, where $\tau_z$ is the probability that the origin belongs to an infinite disagreement component. For independent samples, Section 26 proves exponential decay of connection probabilities for $0<z\le z_*$, where $7/4<z_*<44/25$ is the root specified there, and on a small interval to its right. This is a sufficient range. For $z<(1+z/(1+3z+z^2))^2$, the same section gives an explicit one-step decay rate. At criticality, whether $\tau_{z_c}=0$ remains open.

## Reproduction

Run the following commands in this directory before rebuilding the article.

~~~sh
shasum -a 256 -c SHA256SUMS.txt
python3 -B -W error verify.py
~~~

Python 3.8 or later suffices, with only the standard library. The verifier runs 20 suites. A successful run prints 35 PASS lines ending in `PASS  All finite checks completed`.

Section 13.3 gives the integer coefficient calculation for the two product identities through degree 432 inclusive. It enters the ordered densities and the quantitative conclusions using their contrast. The three-row identity in Section 21 separates the ordered states analytically. The phase count, critical uniqueness, strip estimates and infinite-volume arguments are proved in the article. The other suites are finite examples, described in Section 27, including the critical transfers, contour algebra and path geometry in Section 27.6.

To rebuild the PDF with Tectonic and a populated cache, run the following command. The bibliography is included in the source.

~~~sh
SOURCE_DATE_EPOCH=1798502400 tectonic --only-cached -Z deterministic-mode main.tex
~~~

`SHA256SUMS.txt` covers the six accompanying archival files (`CITATION.cff`, `HardHex-lean4-stage1.tar.gz`, `README.md`, `main.pdf`, `main.tex`, `verify.py`).

## Lean 4 verification

The companion archive `HardHex-lean4-stage1.tar.gz` contains a partial Stage 1 formalization. Its 13 modules include the import module. The 167 export roots include 96 named theorems. `HardHex.classification_zero` proves both directions of Theorem A(0) for measures on the full lattice. The other results include finite Gibbs kernels, replica switching, transfer identities, product formulas and local critical gates. None of the 21 numbered results is formalized in full. The positive-activity classification, the critical spectral estimates, the density asymptotics and the percolation theorems remain outside Lean.

The source digest, statement locations and proof scope refer to the accompanying text. The Lean code, proof exports and kernel logs are unchanged from the archived companion. The stronger exponent in Lemma 3, the field estimates in Section 25 and the independent-sample decay argument in Section 26 are outside Lean. The Python calculation through degree 432 is separate.

To inspect the distribution, extract the archive next to `main.tex` into an empty directory.

~~~sh
mkdir -p HardHex-stage1
tar -xzf HardHex-lean4-stage1.tar.gz -C HardHex-stage1
cd HardHex-stage1
python3 -I -B check_bundle.py
python3 -I -B scope_check.py ../main.tex
~~~

The first script checks the files, recorded reports and both exports. The second checks the manuscript, statement blocks and logged declaration types against their recorded hashes. Neither command replays a proof kernel. The archive's `SCOPE.md` lists the outstanding steps for each result.

## Author contributions and use of AI

Qian Peng and Peiwei Wu conceived the research program, shaped the mathematical framework and proof strategy, reviewed and revised the manuscript and the Lean 4 formalization scope, and take responsibility for the content of the paper. AI assistants (Antigravity and Codex) contributed to proof exploration, Lean 4 formalization, verification scripting, and manuscript drafting.

The article and accompanying materials are licensed under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/).
