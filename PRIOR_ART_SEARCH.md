# Prior-art search record

This file records the literature search behind the paragraph "Related work" of the paper and §6 of
REPORT.md. The search was made on 24 December 2026 between 01:15 and 01:34 UTC, within a limit of
45 minutes set in advance. Later the same day, one attempt to retrieve a revised version of the
target paper was made at 04:22 UTC, the Zenodo record and PDF of [Din26] were downloaded at
05:40:57–05:41:01 UTC and read, and the Crossref record of the published version of the target
paper was retrieved at 05:46:12 UTC. A re-check before release (07:52–07:58 UTC) found a result the
first search had missed, and a screen of full texts followed (08:05–08:23 UTC); both are recorded in
the section "Re-check and full-text screen". Times are UTC, read from the system clock or from file times.
Bibliographic keys are those of the paper; ISV is [ISV25].

## Statement in the paper

> Bouzeffour [Bou26] proves the complete Bernstein property of gamma ratios at a shifted square
> root, which contains the main step of Theorem 1 for m ≥ 2; it does not discuss spheres. Du [Du26,
> Lemma A.1], posted on 22 December 2026, proves (1) analytically in three dimensions for
> 2 < q ≤ 3, with Λ ≥ 1 + (13/32)(2s)^{1+2s}. There the reference kernel R_s on S² is shown to be a
> mixture of heat kernels with a positive weight, through the skew-product decomposition of Brownian
> motion; Λ_{R_s} ≥ 17/4 follows from [ISV25, Proposition 9.3] with the local constant 11/2 [Ji24], and
> b_col is compared with R_s analytically. Theorem 2 was obtained without knowledge of [Du26]; it gives
> sharper constants on the smaller range 2 < q ≤ 7/3, and no priority is claimed for it. Our first
> search, on 24 December 2026, screened [Du26] by its title and abstract, which do not mention this
> result; a re-check found it the same day, before release. A screen of the full texts of the 49 works
> citing [ISV25] in OpenAlex and of the 52 arXiv records whose abstracts contain "Fisher information"
> and "Boltzmann" (90 works: 85 screened in full text, five only through OpenAlex full-text search)
> found no other proof of (1) in the ranges where [ISV25] used floating-point computation, and found
> the representation of Theorem 1 only in [Du26], for m = 2 and with a positive weight. In two
> dimensions, Villani's notes support the range q > 3/2 by a numerical comparison [Vil25, §22] and
> observe that, by continuity, a positivity criterion proved there covers an unspecified range of q
> around the Maxwell case q = 3 [Vil25, Example 19.2]. These searches are bounded, not exhaustive; the
> record is in the bundle.

The search addressed three questions.

* Q1. Is Theorem 1 known: is the chordal Riesz kernel `sin(θ/2)^{−m−2s}` on `S^m` a mixture of heat
  kernels with a completely monotone weight, or, equivalently, is `Φ_s` a complete Bernstein
  function?
* Q2. Can the cited ingredients be checked in their sources: (a) the Funk–Hecke eigenvalues of the
  Riesz kernel on the sphere; (b) the Pavlov–Samko hypersingular representation; (c) the
  characterisation of complete Bernstein functions by the Pick property?
* Q3. Has the condition `|γ| ≤ 2√Λ_b` been verified rigorously for inverse-power-law kernels, in
  3D for `2 < q < 7/3` or in 2D?

## Search 1: works citing ISV

| Source | Query | Run (UTC) | Records |
|---|---|---|---|
| OpenAlex | work `https://doi.org/10.1007/s00222-025-01376-3` | 01:16:45 | 1: W4414909087 (merged with arXiv 2409.01183; `cited_by_count` 50) |
| OpenAlex | `filter=cites:W4414909087`, newest first, 60 per page | 01:16:52 | 49 (all) |
| Semantic Scholar | citations of `arXiv:2409.01183`, limit 100 | 01:17:17 | 32 |

**Screen.** All titles were read; the abstracts of six records were read in OpenAlex (01:17:17).
No title or abstract read claims a rigorous verification of the ISV inverse-power-law condition. The
abstract of [Du26] (OpenAlex W7254015571), read here, concerns propagation of chaos and does not mention
its Lemma A.1, which does prove the condition in 3D; the paper was not opened until the re-check below.
Two records were noted as related:

| Work | Outcome |
|---|---|
| W. Ding, *Salem sets of collision angles for the planar Boltzmann equation*, Zenodo, 2 December 2026, doi 10.5281/zenodo.24743749 [Din26] | 2D; even angular measures carried by Salem sets of dimension at most 1/2, for which `Λ = 0` and the Fisher information can strictly increase; not power-law kernels. Read later (see "Works read") |
| Chen, Huang and Zhang, arXiv 2410.20209 (Bull. Sci. Math. 2024) | improves a pointwise inequality of ISV for even Legendre polynomials on high-dimensional spheres; not the power-law condition |

## Search 2: code

| Source | Query | Run (UTC) | Outcome |
|---|---|---|---|
| GitHub API (read only) | commits, metadata and contents of `luissilvestre/collisionkernel` [Sil24] | 01:16:39 | last commit 2024-08-29; Julia files and notebooks of floating-point subordination experiments in 3D and 2D; no later commits |
| GitHub repository search | `subordinate Brownian motion sphere`; `complete Bernstein function` | 01:32:26 | 0 and 1 results; the one result is unrelated |

## Search 3: keyword searches

| Source | Queries | Run (UTC) | Records |
|---|---|---|---|
| OpenAlex | `Fisher information Boltzmann equation monotonicity` | 01:16:45 | 10 |
| arXiv API | `abs:"complete Bernstein" AND abs:sphere`; `abs:"subordinate Brownian motion" AND abs:sphere`; `abs:"Pick function" AND abs:gamma`; `abs:"Bernstein function" AND abs:"Laplace-Beltrami"`; `abs:"conformal fractional Laplacian" AND abs:sphere`; `abs:"Levy process" AND abs:sphere AND abs:isotropic`; `abs:"Fisher information" AND abs:Boltzmann AND abs:subordinate` | 01:17:36–01:18:39 | 8 |
| Semantic Scholar (relevance search) | `subordinate Brownian motion on the sphere jump kernel` | 01:18:40 | 0 |
| OpenAlex | `complete Bernstein function sphere Laplace-Beltrami`; `subordinate Brownian motion sphere`; `Levy processes on spheres isotropic jump kernel`; `Pick function ratio of gamma functions`; `complete Bernstein function gamma function ratio`; `conformal fractional Laplacian sphere heat semigroup subordination`; `fractional Laplacians on the sphere Minakshisundaram zeta function semigroups`; `spherical hypersingular integrals Riesz kernel sphere`; `stable-like process sphere chordal distance`; `Bernstein function of the Laplacian on the sphere positive definite` (15 results each) | 01:21:16–01:21:24 | 150 |
| web search engine | `"complete Bernstein function" sphere "conformal fractional Laplacian" OR "Riesz kernel" subordinate Brownian motion` | 01:21:30 | 10 |
| arXiv API | `abs:"Fisher information" AND abs:Boltzmann` (newest 30 of 51); the same with `"power law"`, `"inverse power"` or `"power-law"` (3); `abs:"Fisher information" AND abs:"interval arithmetic"` (0); `abs:"Fisher information" AND abs:Boltzmann AND abs:"two dimensions"` (0); two look-ups of single works | 01:24:30–01:25:50 | 30, 3, 0, 0, 1 and 1 |
| OpenAlex | titles of Jin–Li–Xiong and Frank–Lieb; `Pavlov Samko spherical hypersingular integrals`; `Schilling Song Vondracek Bernstein functions theory and applications` (venue confirmation) | 01:28:23 | 15 |
| web search engine | two searches for the conformal fractional Laplacian on spheres and for Frank–Ivanisvili | 01:28:30–01:28:35 | 20 |
| Semantic Scholar (relevance search) | `complete Bernstein function gamma ratio square root conformal fractional Laplacian sphere subordination` | 01:29:00 | 0 |
| OpenAlex | `positive definite functions on spheres chordal distance completely monotone heat kernel mixture`; `hypersingular integral sphere Levy process jump kernel subordination`; `conformally invariant fractional Laplacian sphere Markov semigroup Levy measure` | 01:32:22–01:32:26 | 34 |

The keyword searches found Bouzeffour's paper (OpenAlex, 01:21) and the related works listed below;
none states Theorem 1 for the sphere, and none reports a rigorous verification of the ISV condition.

## Works read

Each work below was downloaded into its own folder and examined as text extracted from the PDF, in
the parts named.

| Work | Source | What was checked |
|---|---|---|
| F. Bouzeffour, *Complete Bernstein functions from gamma ratios with square root arguments*, Mathematics 14(21) (2026) 3886, doi 10.3390/math14213886 [Bou26] | publisher's PDF, open access (CC BY), 20 pages, read 01:23 (abstract and HTML page seen at 01:21) | Received 30 September 2026, published 25 October 2026. Theorem 1: for all `κ > 0` and `0 < s < 1`, `m_{κ,s}(z) = κ^{2s} Γ(a + ν(z))/Γ(b + ν(z))`, with `a = 1/2 + s`, `b = 1/2 − s` and `ν(z) = √(b² + z/κ²)`, is a complete Bernstein function; explicit Stieltjes density (eq. (8)), zero drift, killing term. Spheres, Laplace–Beltrami operators, the Riesz kernel and kinetic theory are not mentioned. |
| R. L. Frank and E. H. Lieb, arXiv 1010.5821v3 [FL12] | arXiv PDF, 01:27 | Corollary 4.3, eq. (4.7): eigenvalues of `(1 − ω·η)^{−α}` on spherical harmonics, attributed (without proof) to Beckner [Bec93]; after the reflection and duplication formulas this is Lemma 3.1 of the paper. |
| T. Jin, Y. Y. Li and J. Xiong, arXiv 1111.1332v1 (J. Eur. Math. Soc.) [JLX14] | arXiv PDF, 01:27 | eq. (1.4): the operator `Γ(B + 1/2 + σ)/Γ(B + 1/2 − σ)`, `B = √(−Δ + ((n−1)/2)²)`, as a hypersingular integral with kernel `|ξ − ζ|^{−n−2σ}`, attributed to Pavlov and Samko [PS84]. |
| K. Castillo, arXiv 2609.19186 [Cas26] | arXiv PDF, 01:30 | Theorem 2.1 (a function is complete Bernstein if and only if it extends holomorphically to `ℂ ∖ (−∞, 0]` and maps the upper half-plane into itself), attributed to Schilling, Song and Vondraček [SSV12], Theorems 6.2 and 6.9. |
| D. Applebaum and T. Le Ngan, arXiv 1703.00334 | arXiv PDF, 01:29 | Section 6: invariant Feller processes on spheres; no chordal Riesz kernel and no gamma-ratio complete Bernstein function. |
| M. Kwaśnicki and J. Mucha, arXiv 1707.02475 | arXiv PDF, 01:31 | text searched, not read in full: extension technique for complete Bernstein functions of the Laplacian; conformal operators appear only in the bibliography; no statement on spheres or gamma ratios. |
| P. L. De Napoli and P. R. Stinga, arXiv 1709.00448v2 | arXiv PDF, 01:31 | closest related item: Theorem 6.3 treats a power of a Dirichlet-to-Neumann operator on `S^{n−1}`, whose kernel is obtained by Poisson-semigroup subordination and is of chordal-Riesz form only asymptotically; not the gamma-ratio operator and not the exact chordal kernel. |
| C. Imbert, L. Silvestre and C. Villani, arXiv 2409.01183v1 [ISV25] | arXiv PDF, 01:31 | the target paper (PROOFS.md gives the line references). On p. 5 the authors write that they do not know how to prove that the inverse-power-law kernels are subordinate, and check numerically that they are close to subordinate kernels. |
| C. Imbert, *Fisher information for solutions of the Boltzmann equation*, arXiv 2509.03045 (Journées Équations aux Dérivées Partielles, 2026) | arXiv PDF, 01:31 | Theorem 4 and the surrounding text; the computations for very soft potentials are attributed to Silvestre. |
| C. Villani, arXiv 2501.00925v5 | arXiv PDF, 01:31 | Theorem 22.4 and Example 22.5: kernels associated with `−g(−Δ)` for Bernstein-type `g`; the subordination technique is attributed to Silvestre and Imbert. No chordal Riesz kernel and no gamma ratio. |
| W. Ding, *Salem sets of collision angles for the planar Boltzmann equation*, Zenodo record 24743750 (version 1 of doi 10.5281/zenodo.24743749), 2 December 2026, CC BY 4.0 [Din26] | Zenodo PDF, 19 pages, 467,508 bytes, SHA-256 4486fe43736f5cfefb99f70892bd8a476a5c0856ddbc514dab940b1b0d693a62 (its MD5 matches the record), downloaded 05:41:01 | Abstract, introduction with Theorem 1.1, and bibliography read; the full text searched for potentials and power laws. Theorem 1.1: for each `s ∈ (0, 1/2]` there is a compact set of Hausdorff and Fourier dimension `s` in the projective circle such that every even angular probability measure carried by it has `Λ_ν = 0`, and, for every such measure and every nonconstant radial rate in a class containing `r^γ`, `−2 < γ ≤ 2`, the Fisher information strictly increases on a time interval along a solution with positive analytic initial data. Measures carried by such sets are singular with respect to arc length; inverse-power-law potentials are not discussed. Ding cites the published ISV (Invent. Math. 243 (2026) 127–179) and refers to its Theorem 1.2, Propositions 7.6, 7.11 and 9.11 and Lemma 8.1 under the same numbers as arXiv v1, with one-sentence summaries of their conclusions that agree with v1 (compared with v1 lines 158, 1290, 1486, 1781 and 1508; for Proposition 9.11 Ding records `Λ ≥ d`, where v1 states `Λ_b = d`). |

Abstracts or search-result summaries only: Lu and Yang, arXiv 2310.15973 (fractional GJMS
operators on hyperbolic spaces, cited by Bouzeffour); Frank and Ivanisvili, J. Funct. Anal. 281
(2021) 109145 (hypercontractivity of the fractional-Laplacian semigroup on `S^n`); Papageorgiou,
Potential Anal. (2023); Garofalo and Tralli, arXiv 2011.10828 and 2007.07708 (intertwining formulas on
groups of Heisenberg type, the closest analogue in the CR setting; not opened); Chen–Huang–Zhang
(above).

A local floating-point check, not part of this package: the Stieltjes density obtained by shifting
eq. (8) of [Bou26] (with `κ = 1`) reproduces `Φ_s(ℓ(ℓ+m−1))` for `m = 1, 2, 3` and `s = 0.3, 0.7` to a
relative error below 1e−20 (27 cases in all; at `s = 0.95` the quadrature error was 4e−4, from the
slowly decaying tail).

## The target paper's other versions

* Statements used: arXiv 2409.01183v1 (2 September 2024).
* Published version: Invent. Math. 243(1) (2026) 127–179, published online 7 October 2025 (Crossref
  record for doi 10.1007/s00222-025-01376-3, one request, 05:46:12 UTC). Its text was not compared with
  v1 directly. Access record: the publisher's site presented an automated-access check, which was not
  bypassed; one request for the version deposited on HAL (hal-04687106), at 04:21:55–04:23:55 UTC,
  returned a gateway time-out (HTTP 504) after 120 s and was not repeated.
* Cross-check: [Din26], which cites the published version, refers to its Theorem 1.2, Propositions 7.6,
  7.11 and 9.11 and Lemma 8.1 under the same numbers as v1 and summarises their conclusions consistently
  with v1 (for Proposition 9.11 it records `Λ ≥ d`, where v1 states `Λ_b = d`); it does not restate them
  in full. Theorem 1.2 and Proposition 7.11 are among the statements used here; the other statements used
  have no such cross-check.

All references to ISV in this package are to arXiv 2409.01183v1.

## Re-check and full-text screen

**Re-check, 07:52–07:58 UTC.** The citing works and the arXiv keyword search of Search 1 and Search 3 were
run again, and the newest 300 arXiv submissions in each of math.AP, math-ph and math.CA were screened
for kinetic terms. OpenAlex still listed 49 works citing ISV; the arXiv search `abs:"Fisher information" AND
abs:Boltzmann` returned 52 records (51 at 01:24:30), the new one being arXiv 2612.39622. Two papers were
downloaded and read at the relevant lines:

* K. Du, *Cumulative collisions and quantitative chaos in Kac's program*, arXiv 2612.36337v1 [math.AP],
  submitted 22 December 2026 05:54 UTC; 60 pages; PDF SHA-256
  3700a076ab9b2182d9f06e5abb7883ebf713dfe2ef797e1d712ecc5dd457a9d4 [Du26]. Its Lemma A.1 (Appendix A)
  proves analytically that `4Λ_b − γ² ≥ 7/5 + (5/2)(s − 4/5)²` for the 3D inverse-power-law kernels of
  `U = κ|x|^{−1/s}`, `1/2 ≤ s < 1` (that is, `2 < q ≤ 3`, with `s = 1/(q−1)` as in the paper), on the
  strip `−1 ≤ γ + 2s ≤ 0`, which contains the physical curve; the bound is
  `Λ_b ≥ 1 + (13/32)(2s)^{1+2s}`, about 2.12 at `q = 7/3` and 4.25 in the limit `q → 2`. The reference
  kernel is `sin^{−2−2s}(θ/2)`, which is `R_s` of Theorem 1 for `m = 2`. It is shown to be a mixture of
  heat kernels on `S²` with a positive weight, by the skew-product decomposition of Brownian motion. Its
  constant is at least `3Φ(11)/Φ(6) ≥ 17/4` by [ISV25, Prop. 9.3] with Ji's local constant 11/2. The
  comparison with `b_col` is analytic, and [ISV25, Prop. 7.11] covers the remainder. Not in [Du26]:
  anything in two dimensions, Theorem 1 for `m ≠ 2`, and a completely monotone weight.
* C. Liu, arXiv 2612.39622v1: collision kernels that are mixtures of heat kernels with a weight of
  inverse-power-law order (its §1.2, assumptions (1.6) and (H)); it does not treat the inverse-power-law kernels
  themselves.

Theorem 2 was obtained without knowledge of [Du26]. Over the 32 boxes of Theorem 2, the certified lower
bound for `Λ_b` exceeds Du's bound at the left end of the box, where Du's bound is largest, by a factor of
at least 1.14 (smallest on `[2, 193/96]`). This is a floating-point comparison of the printed bounds, not
part of the certificate.

**Full-text screen, 08:05–08:23 UTC.**

| Step | Run (UTC) | Records |
|---|---|---|
| OpenAlex `filter=cites:W4414909087` | 08:05:27 | 49, all marked as having full text |
| OpenAlex full-text search within the 49: "two dimensions", "two-dimensional", "inverse power", "power law", "heat kernel", "completely monotone", "Riesz", "Fisher information" | 08:05:30–08:06:08 | 3, 9, 11, 18, 5, 3, 4, 47 |
| arXiv API `abs:"Fisher information" AND abs:Boltzmann`, all records | 08:06 | 52 |
| PDFs: 79 from arXiv, at least 3.5 s apart; 9 from open-access hosts for citing works without an arXiv identifier | 08:07:05–08:17:01 | 83 retrieved, 5 not retrieved; no HTTP 429 |

The 40 citing works with an arXiv identifier and the 52 keyword records share 11, so the screen covers
81 arXiv records and 9 other citing works, 90 in all. 85 were screened in full text: 79 downloaded arXiv
PDFs, the two arXiv papers read in the re-check, and four open-access PDFs (two of the OpenAlex records
are the same Oberwolfach report, 2025/33, which has identical extracted text from both hosts). Five were
not retrieved and were checked only through the OpenAlex full-text search above: two HAL documents timed
out after 120 s (a thesis on the JKO scheme, and a note on the Guillen–Silvestre estimates for the Landau
equation), and PhilPapers refused three essays titled *Universal Variational Paradigm* (HTTP 403); none
was retried. None of the five matches "two dimensions", "two-dimensional", "inverse power", "heat kernel",
"completely monotone" or "Riesz"; one essay matches "power law" and could not be read.

Method. Text was extracted with pdftotext. A script flagged every passage in which a term for the
constant (`Λ`, "best constant", "Fisher gap", `2√Λ`) occurs within six lines of a term for two dimensions
(two-dimensional, planar, `d = 2`, the circle) or for inverse power laws or hard spheres, and every passage
in which "heat kernel" occurs within four lines of a term for the object of Theorem 1 (subordination,
completely monotone, complete Bernstein, chordal, Riesz, mixture of heat kernels). It flagged 76 passages
in 20 works; the 65 outside [ISV25] itself were all read, and where a passage concerned the condition the
surrounding section was read too. A second pass flagged passages where "power law" or "inverse power"
occurs within ten lines of both a two-dimensional term and "Fisher"; it found three works, all read. The
phrases "complete Bernstein" and "chordal" occur in none of the 85 texts.

| Work | Finding |
|---|---|
| [Du26] | 3D, `2 < q ≤ 3`, analytic (above). The only proof of the condition found in the ranges where [ISV25] used floating-point computation. |
| C. Villani, *Fisher information in kinetic theory*, arXiv 2501.00925v5 [Vil25] | §22 (after Remark 22.7): numerical comparison of the inverse-power-law kernels with combinations of heat kernels, for 2D `q > 3/2` and 3D `2 < q < 7/3`, described there as not a purely mathematical proof. Example 19.2: in 2D, by continuity, the positivity criterion of Theorem 19.1 covers an unspecified range of `q` around the Maxwell case `q = 3`; Example 19.3: it does not cover `q = 2`. |
| C. Imbert, arXiv 2509.03045 | §1.5: 2D hard discs by comparison with a constant kernel; 3D `q ≥ 7/3` by [ISV25, Prop. 7.11]; the 3D very soft range by Silvestre's numerical computations. No 2D inverse-power-law case. |
| Y. Gui and L.-B. He, arXiv 2612.19723 | Remark 1.6: 3D only; states that the range `2 < q < 7/3` rests on the numerical evidence of [ISV25, App. A]. |
| C. Tabary, arXiv 2604.13855 | Appendix B: 3D, `q ∈ (2, 7/3]`, using the numerical comparison of [ISV25] (`c1/C2 > 0.95`) and [ISV25, Prop. 9.3]. |
| [Din26] (Zenodo PDF) | 2D angular probability measures carried by Salem sets; no inverse-power-law kernels. |
| L. Silvestre, arXiv 2604.04861 | 2D example in which the entropy production increases, for a kernel concentrated at one angle and one relative speed; not the condition. |

The other flagged passages use `Λ` for unrelated quantities.

## Outcome

* Q1. The complete Bernstein step is known: it is Theorem 1 of [Bou26] with `κ = 1`, after the real
  shift `μ ↦ μ + (m−1)²/4 − (1/2 − s)²` and subtraction of the value at `μ = 0` (for `m = 1` the shift
  reaches the branch point). For `m = 2`, [Du26, Appendix A] shows that the chordal Riesz kernel is a
  mixture of heat kernels with a positive weight and uses it as a reference kernel for ISV in 3D (found
  on re-check). The statement for `m ≠ 2`, and the completely monotone weight, were not found.
* Q2. (a) and (b) were checked in the texts of [FL12] and [JLX14]; (c) only through [Cas26].
* Q3. In 3D, [Du26, Lemma A.1] proves the condition analytically for `2 < q ≤ 3` (found on re-check;
  the first search had read only its title and abstract). In 2D no proof was found: [Vil25, §22]
  supports the range numerically, and [Vil25, Example 19.2] covers an unspecified range of `q` around
  `q = 3` by continuity, for another criterion. The numerical repository [Sil24] had no commits after
  29 August 2024.

## Not covered

* The book [SSV12]; the gamma-ratio literature of Berg, Pedersen, Alzer and Kwaśnicki; Pavlov–Samko
  [PS84] and Samko's monograph; Beckner [Bec93]; Lieb (1983); the literature on conformally covariant
  operators (Branson, Graham–Zworski, Chang–González); the positive-definite-function literature
  beyond one query.
* Google Scholar, zbMATH and MathSciNet were not used; Zenodo was seen only through OpenAlex, apart
  from the record and PDF of [Din26].
* Rate limits (HTTP 429): Semantic Scholar refused requests at 01:18:41 and 01:29:45 and was not used
  after 01:29:45; the arXiv API refused a request at 01:25:50 and was not used after that.

* The full-text screen depends on the terms it searches for: a statement phrased without them could be
  missed. Five works were checked only through OpenAlex full-text search.

The "not found" statements are therefore bounded, not exhaustive.
