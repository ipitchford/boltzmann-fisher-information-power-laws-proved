# REPORT: a rigorous replacement for the numerical step of Imbert–Silvestre–Villani for inverse-power-law kernels

The target paper is C. Imbert, L. Silvestre and C. Villani, *On the monotonicity of the Fisher information
for the Boltzmann equation*, Invent. Math. 243(1) (2026) 127–179 (published online 7 October 2025), doi
10.1007/s00222-025-01376-3, arXiv 2409.01183v1, cited below as ISV. Numbers of equations, results, pages and lines refer to arXiv v1
(see PROOFS.md for the line numbering). ISV Theorem 1.2 needs `|γ| ≤ 2√Λ_b`.

* In 3D, `Λ_b ≥ 1` (ISV Prop. 7.11) covers `q ≥ 7/3`.
* For `q ∈ (2, 7/3)`, ISV rely on floating-point comparisons (§1, p. 5; App. A.2).
* In 2D, all of the inverse-power-law range is numerical (App. A.3).

This package certifies the whole 2D range `q > 3/2`, the range `q ≥ 901` uniformly in `q`, and gives an
interval-arithmetic certificate with an analytic lemma for the 3D range. In 3D, Du (arXiv:2612.36337v1,
posted on 22 December 2026, Lemma A.1) had already proved the condition analytically for `2 < q ≤ 3`,
with the chordal Riesz kernel on `S²` (Lemma S with `n = 2`) as reference; Theorem B is an independent
proof with sharper constants (§6). Full arguments are in PROOFS.md and in the paper
(paper/isv-power-law.pdf). The work is computer-assisted and AI-assisted. It has
been checked internally, including an AI-assisted adversarial review of the proofs and the code; it has
not been peer reviewed and is not formally verified in a proof assistant.

The paper numbers the results differently from this report and PROOFS.md: Lemma S is Theorem 1 of the paper,
Theorem B is Theorem 2, Theorems C and C′ are Theorem 3(a)–(c) and 3(d), Lemma M is Lemma 2.1, and
Lemma L is Lemma 2.2. AI_INDEX.md lists the correspondence in full.

## 1. Claims, exactly as established

**Lemma S (analytic; PROOFS.md Part A).** For every `n ≥ 1` and `s ∈ (0, 1)`, the chordal Riesz kernel
`R_s(θ) = sin(θ/2)^{−n−2s}` on `S^n` equals `∫_0^∞ h_t ω(t) dt` almost everywhere, with `ω ≥ 0`
completely monotone. Hence, for `d = n + 1`, ISV Prop. 9.3 gives
`Λ_{R_s} ≥ d Φ(2Λ_local)/Φ(2d)`, where `Φ(μ) = R(1/2 + √(μ + (n−1)²/4)) − R(n/2)`,
`R(z) = Γ(z+s)/Γ(z−s)`, and `Λ_local` is any constant for which ISV's inequality (9.2) holds (PROOFS.md §0).

* 3D: `Λ_local = 11/2` (ISV Thm 9.4, whose proof ISV credit to Ji) and `Λ_{R_s} ≥ 3Φ(11)/Φ(6)`.
* 2D: `Λ_local = 4` (Lemma L) and `Λ_{R_s} ≥ 2Φ(8)/Φ(4)`.

**Lemma L (analytic; PROOFS.md §0.1).** On `S¹`, ISV's inequality (9.2) holds with `Λ_local = 4` for every
smooth even `f > 0`, and 4 is optimal. This is the 2D case of ISV Thm 9.4, proved here in a few lines.

For `n ≥ 2` the complete Bernstein step of Lemma S is a consequence of a theorem of Bouzeffour (§6); the proof
given here is independent and also covers `n = 1`.

**Theorem B (3D, computer-assisted; cert/gateB_3d.py).** Let `q ∈ (2, 7/3]`, `s = 1/(q−1)` and
`γ = 1 − 4s`.

* The inverse-power-law angular kernel satisfies `c1 R_s ≤ b_col ≤ C2 R_s` pointwise on `θ ∈ (0, π)`,
  with certified `c1/C2 ≥ 0.8431`.
* `Λ_{R_s} ≥ 4.7897`.
* Hence, multiplying the two certified bounds box by box, `Λ_{b_col} ≥ 4.0391 > 9/4 ≥ γ²/4`. The value
  4.0391 is the smallest per-box product (line B3 for `q ∈ [223/96, 7/3]`); it is larger than
  `0.8431 × 4.7897`, because the two minima are attained on different boxes.
* These use `Λ_local = 11/2` (ISV Thm 9.4). With the older value `Λ_local = 4.73` (Guillen–Silvestre, as quoted
  by ISV) the conclusion still holds: `Λ_{R_s} ≥ 4.2624` and `Λ_{b_col} − γ²/4 ≥ 1.9379` (line B4).

With ISV's analytic range `q ≥ 7/3`, the hypothesis of ISV Theorem 1.2 holds for every `q > 2` in 3D.
No uncertified floating-point bound remains in that chain. Binary64 is used only to build grids, choose
formula branches and seed searches; each such use is followed by exact or interval checks.

**Theorem C (2D, computer-assisted; cert/gateC_2d.py).** The 2D hypothesis `|γ| ≤ 2√Λ_b`, with
`γ = (q−3)/(q−1)`, holds for every `q ∈ (3/2, 901]`.

**Theorem C′ (2D, every `q ≥ 901`, computer-assisted; cert/gateC_ext2d.py; PROOFS.md Part E).** For every
`q ≥ 901` the symmetrised 2D kernel satisfies (1.7) against `t P_s` (`t = 1/(q−1)`) with `c1 ≥ 0.7573` and
`C2 ≤ 4.0697`, so `c1/C2 ≥ 0.1860`, and `Λ_b ≥ 0.3721 > 1/4 > γ²/4`. The bounds hold for all `q ≥ 901` at
once: the enclosures use only `g_{900} ≤ g_n ≤ sec²φ`, and the grazing region `λ ≤ 1/16` is handled by
analytic lemmas. Together with Theorem C, the hypothesis of ISV Theorem 1.2 holds for **every `q > 3/2`**
in 2D. (The hard-disc limit `q = ∞` itself is not claimed.)

**Lemma M (PROOFS.md §0).** `Λ_{b1+b2} ≥ min(Λ_{b1}, Λ_{b2})`, from the linearity in `b` of both sides of
(1.4) (ISV Lemma 4.6). The certificates do not depend on it.

## 2. Certified numbers

Unless stated otherwise, every certified number below is copied from the reference outputs in
cert/expected/, rounded outward. The margin ratios in the 2D subsection are computed from the printed
bounds and rounded down; floating-point values are marked as such and are not part of the proof.

### Symbol check (cert/fh_symbol_check.py)

195 PASS lines in 0.5 s:

* 150 checks: the Funk–Hecke closed form, `acb` quadrature and an exact Beta sum agree, for
  `n = 1, 2, 3`, five values of `s` and `ℓ = 1, …, 10`;
* 45 controls: a wrong shift is rejected every time.

### 3D, `q ∈ (2, 7/3]` (cert/gateB_3d.py)

`M = 256` φ-pieces and 64 λ-points per octave over `[2^−12, 2^14]` plus both tails; 32 `q`-boxes of
width `1/96`; 37–39 s.

| quantity | certified value |
|---|---|
| `Λ_R(s)`, `s ∈ [3/4, 1]` | ≥ 4.80193 (exact minimum over 400 `s`-boxes); `Λ_R(3/4) ∈ [4.805207, 4.805208]`, `Λ_R(1) = 11/2` |
| `Λ_R` lower bound per `q`-box | 4.7897 (`q` near 7/3) to 5.4410 (`q` near 2) |
| `c1/C2` | ≥ 0.8431 everywhere; ≥ 0.8936 on `[2, 193/96]` |
| needed `c1/C2 = γ²/(4Λ_R)` | ≤ 0.4136 |
| `Λ_{b_col}` lower bound | ≥ 4.0391, at `q → 7/3`; 4.8624 at `q → 2` |
| small-angle constant `s·G1^{2s}` | 1.019463053 (`q = 9/4`) and 1.003701347 (`q = 2.01`); ISV's formula (App. A.1) evaluated separately in double precision gives the same to 1e-9 (ISV print the formula, not these values) |
| `q = 2` Rutherford control | every enclosure contains 1/16; certified range [0.06123, 0.06378] |

Coarser settings also pass: with `M = 256` and 16 λ-points per octave, the minimum `c1/C2` is 0.8042 (a
separate run, not among the reference outputs).

Negative controls, each detected as a failure:
* NC1: generic `Λ = 1`;
* NC2: wrong exponent `s − 1/20`;
* NC3: float value plus 0.005 at four sample `q`;
* NC4: Rutherford constants 1/15 and 1/17;
* NC5: `Λ_R ≥ 4.81`.

Robustness (line B4): with the older 3D constant `Λ_local = 4.73` (Guillen–Silvestre) in place of Ji's
11/2, every `q`-box still passes, with `Λ_{R_s} ≥ 4.2624` and `Λ_{b_col} − γ²/4 ≥ 1.9379`.

### 2D, `q ∈ (3/2, 901]` (cert/gateC_2d.py)

`M = 256` graded pieces and 64 λ-points per octave; 1030–1100 s per run.

| q range | reference, comparison | boxes | min certified `c1/C2` | Λ lower bounds |
|---|---|---|---|---|
| (3/2, 8/5] | `R_s + R_{1/2}`, pointwise | 20 | 0.698127 | 3.3516 – 3.9382 |
| [963/640, 1459/64] ≈ [1.5047, 22.797] | `R_s`, symmetrised (ISV (1.7)) | 129 | 0.090713 | 2.2681 – 3.9666 |
| [20, 901] | `P_s` (periodised, `(−Δ)^s` on `S¹`), symmetrised | 61 | 0.124428 | 2.0007 – 2.0332 |

With the pointwise comparison, `R_s` alone covers only ≈ [1.520, 15.28].

On every box the product of the certified `c1/C2` and the certified lower bound for `Λ` exceeds the
certified upper bound for `γ²/4`. The smallest ratio of the two is 1.50 on the `R_s + R_{1/2}` boxes, 1.15 on
the `R_s` boxes of `[8/5, 20]`, and 1.0003 on the `P_s` box `[872, 880]`; the `R_s` boxes added beyond
`[8/5, 20]` have ratios down to 1.00005 by construction (the range was extended until the comparison failed)
and are not needed, since the other two references cover those ends.

The certified `P_s` ratio falls from 0.624 at `q = 20` to 0.1244 at `q = 901`, while the float value only
falls from 0.91 to 0.75: the mesh is graded towards `φ = 0`, and near `φ = π/2` its pieces (about `π/M`,
0.012) are comparable with the boundary layer of width `n^{−1/2}` (0.033 at `n = 900`).

Positive controls:
* the 2D Rutherford case `q = 2`, where `ρ2 ≡ 1/4`;
* the closed form at `q = 3`;
* `Λ_R(1/2) = 2√2`, `Λ_R(1) = 4`, and the corresponding values for the mixture;
* `P_{1/2} = 1/(4 sin²(θ/2))`.

Nine negative-control lines (six kinds, NC1–NC6) are each detected as failures. Line C7 confirms that
the symmetrised window search never fell back (301 box lists checked). Line C0 checks the `λ`-grid exactly.
The reference run gave 250 PASS lines and no FAIL line, in 1039.7 s.

### 2D, every `q ≥ 901` (cert/gateC_ext2d.py)

`M = 3000` `φ`-pieces graded towards `π/2`, 32 `λ`-points per octave on `[2^−4, 2^24]` (897 exact nodes),
tail `λ ≥ 2^24` by Lemma E2; `t ∈ [0, 1/900]` as one ball; about 5 s.

| quantity | certified value |
|---|---|
| region `λ ≥ 1/16`, symmetrised ratio | `r ∈ [0.9393, 1.1372]` (129 primary boxes) |
| tail, `G_{−1/2}(n)` and `b` | `G_{−1/2} ≤ 1.001831`; `b ∈ [0.49908, 0.50056]` |
| region `λ ≤ 1/16`, inputs | `Θ(1/16) ≤ 0.4900`, `A(1/16) ≥ 7.64`, `R ∈ [0.63518, 0.63804]`, partner `b ∈ [0.48321, 0.50056]` |
| region `λ ≤ 1/16`, bounds | `r ≥ min(0.9130, 0.7573)`; `r ≤ max(2.0319, 4.0697, 0.9842)`; `b2 ≤ 0.1246`, `C(1/16) ≥ 4.0453` |
| claim | `c1 ≥ 0.7573`, `C2 ≤ 4.0697`, `c1/C2 ≥ 0.1860` (needed 1/8; margin 1.48×), `Λ_b ≥ 0.3721` |

Cross-check C8.8: per-`n` enclosures computed with the quadrature used for `q ≤ 901` (`n = 900, 4000`;
`λ = 1/4, 1, 16`) meet the uniform enclosures. Line C8.3a checks that every box for `λ ≥ 1/16`, the tail box
included, has finite ends and non-empty `θ`- and `b`-ranges. Negative controls, each detected: NC8a (per-`n`
`Θ_λ` scaled by 1.05 misses the uniform enclosure), NC8b (kernel times `(θ/π)²` gives only
`c1/C2 ≥ 0.0660 < 1/8`), NC8c (`c1/C2 ≥ 0.71` refused), NC8d (Lemma E3 guard refuses `X = 1/2`), NC8e (a
planted box with a reversed `θ`- or `b`-range is rejected by C8.3a).

The floating-point probe (float/ext2d_probe.py, not part of the proof) gives a symmetrised `c1/C2` of 0.9125
at `n = 19`, 0.7475 at `n = 900`, 0.7198 at `10^4`, 0.7084 at `10^6` and 0.7072 at `10^8`, tending to `1/√2`.
The certified 0.1860 is limited by the crude analytic upper bound 4.0697 in the grazing region (the float
maximum of `r` at `n = 900` is about 1.11).

## 3. What is rigorous and what is cited

**Proved or certified here:**
* Lemma A1 (Funk–Hecke symbol): derivation and Arb check.
* Lemma A2 (Pick property): a proof by the reflection formula and a Phragmén–Lindelöf argument.
* Kernel identification A.3.
* The parametrisation from ISV App. A.1, and the two exact forms of `ρ`.
* All monotonicity lemmas and `G1` in closed form.
* The quadrature and box-enclosure argument.
* Part E: the bounds on `g_n`, Lemma E1 (`Θ_λ` against its hard-disc limit, with error `λ^{−3/2}/(n+1)`),
  the tail Lemma E2, the grazing-region Lemma E3, the Hurwitz-zeta bounds and convexity of the reference
  (Lemma E4), and the hull enclosures valid for all `n ≥ 900` at once.
* Lemma M and the reading of Prop. 2.5 as an inequality.
* Lemma L: ISV's inequality (9.2) on `S¹` with the optimal constant `Λ_local = 4`, and the observation that
  Prop. 9.3 and Cor. 9.10 use ISV Thm 9.4 only through (9.2).
* Every certified number in §2: these are Arb enclosures, at 96 bits in gateB_3d.py and gateC_2d.py and at 128 bits
  in fh_symbol_check.py and gateC_ext2d.py. Binary64 is used only to build grids, choose formula branches
  and seed searches; each such use is followed by exact or interval checks, so no uncertified
  floating-point bound remains.

**Cited, not re-proved:**
* ISV Theorem 1.2, (1.4), (1.7)/Prop. 2.5, Lemma 4.6, Prop. 9.3 (applied to a sum of kernels through the
  sum of their weights), Prop. 7.11 and Cor. 9.10. Prop. 9.3 and Cor. 9.10 are used with any constant for
  which (9.2) holds: their proofs use ISV Thm 9.4 only through (9.2), in Lemma 9.7 (PROOFS.md §0).
* In 3D, `Λ_local = 11/2` from ISV Thm 9.4, which ISV credit to Ji (ISV ref. [24]); that proof is not
  reproduced here. The 3D bound also holds with 4.73, the earlier value of Guillen–Silvestre (ISV ref. [17])
  quoted by ISV at line 1625 (line B4). In 2D, `Λ_local = 4` is proved here (Lemma L).
* The Funk–Hecke formula: Frank–Lieb Cor. 4.3, eq. (4.7), verified from the text; Beckner 1993 was not
  opened.
* The Pavlov–Samko representation, through Jin–Li–Xiong eq. (1.4), verified from the text.
* Schilling–Song–Vondraček Theorem 6.2 (the Pick-function characterisation of complete Bernstein
  functions), seen only as stated in Castillo, arXiv 2609.19186.
* DLMF 5.11.12 (Stirling).

## 4. Run times

Wall-clock times on the reference machine (ENVIRONMENT.md), one thread per script, on 24 December 2026.

| Run | Time |
|---|---|
| cert/fh_symbol_check.py | 0.5 s |
| cert/gateB_3d.py | 37–39 s |
| cert/gateC_2d.py | 1030–1100 s |
| cert/gateC_ext2d.py | about 5 s |
| float/ext2d_probe.py (six values of `n`) | about 1 s |
| `cert/run_all.sh` (all four certificates, one at a time) | 18–19 minutes |
| `verify.sh quick` | about 45 s |
| `verify.sh full` | 18–19 minutes |

## 5. Replay

`cert/run_all.sh` replays every certificate in place with `python -I -O`, single-threaded, writes a new
`cert/runs/<UTC stamp>/` folder, and compares each output with `cert/expected/` byte for byte, excluding
lines that start with TIME. `cert/run_all.sh --quick` omits `gateC_2d.py`. `verify.sh quick|full` re-runs
the scripts in a fresh folder and compares exit statuses, verdicts and certified numbers with the reference
outputs (README.md, "Checking the results"); it is the check to use on another platform.

The scripts contain no `assert` statements: every condition is printed as a PASS or FAIL line, and each
script exits with status 1 if any condition fails.

## 6. Prior-art record for Lemma S

The search was bounded to 45 minutes and ran on 24 December 2026, 01:15–01:34 UTC. PRIOR_ART_SEARCH.md
gives the queries, sources and findings.

* **The analytic core is known.** Bouzeffour, *Mathematics* 14(21) (2026), 3886, doi
  10.3390/math14213886, published 25 Oct 2026. Theorem 1 states that
  `κ^{2s} Γ(1/2+s+ν)/Γ(1/2−s+ν)`, with `ν = √((1/2−s)² + z/κ²)`, is a complete Bernstein function for
  all `0 < s < 1`.
  * The complete Bernstein step of Lemma S is this theorem after a real shift, for spheres of dimension
    `n ≥ 2`. The proof given here also covers `n = 1`.
  * No novelty is claimed for the complete Bernstein step; Bouzeffour is cited for it.
* **Three dimensions, found on re-check.** K. Du, arXiv 2612.36337v1, posted on 22 December 2026, proves
  the ISV condition analytically for the 3D inverse power laws with `2 < q ≤ 3` (Lemma A.1:
  `Λ_b ≥ 1 + (13/32)(2s)^{1+2s}`, about 2.12 at `q = 7/3`). The reference kernel is the chordal Riesz kernel
  on `S²`, shown there to be a mixture of heat kernels with a positive weight. Theorem B was obtained without
  knowledge of that paper; it is an independent, computer-assisted proof for `2 < q ≤ 7/3` with sharper
  constants, and no priority is claimed for it. The first search (01:16–01:17 UTC) listed Du's paper
  among the works citing ISV and read its abstract, which does not mention this result; a re-check found it
  at 07:52–07:58 UTC, before release.
* **Full-text screen (08:05–08:23 UTC).** The full texts of the 49 OpenAlex citers of ISV and of the 52
  arXiv records whose abstracts contain "Fisher information" and "Boltzmann" were screened: 90 works, 85
  in full text and five through OpenAlex full-text search only. No other proof of the condition was found
  in the ranges where ISV used floating-point computation, in 2D or 3D. In 2D, Villani's notes (arXiv
  2501.00925v5, §22) support the range `q > 3/2` numerically and observe (Example 19.2) that, by
  continuity, another criterion covers an unspecified range of `q` around the Maxwell case `q = 3`.
* **Not found:** the sphere statement of Lemma S for `n ≠ 2` or with a completely monotone weight (for
  `n = 2`, Du's Appendix A gives a positive weight and uses the kernel as an ISV reference kernel).
  Silvestre's numerical repository had had no commits since 2024-08-29 when it was checked.
* **Related:** W. Ding (Zenodo, version 1, 2 December 2026, doi 10.5281/zenodo.24743750; abstract,
  introduction, Theorem 1.1 and bibliography read). Theorem 1.1 gives, for each `s ∈ (0, 1/2]`, a compact
  set of Hausdorff and Fourier dimension `s` in the projective circle such that every even angular
  probability measure carried by it has `Λ = 0`; for every such measure and every nonconstant radial factor
  in a class that contains `|v − v*|^γ`, `−2 < γ ≤ 2`, the Fisher information strictly increases on a time
  interval along a solution with positive analytic initial data. These measures are singular with respect to
  arc length; inverse-power-law kernels, which have densities, are not discussed there.

**Limits of the search:**
* Semantic Scholar and the arXiv API hit rate limits (HTTP 429).
* These sources were not opened: the Schilling–Song–Vondraček book, Pavlov–Samko 1984, Beckner 1993,
  and the Berg/Pedersen gamma-ratio literature.
* zbMATH and MathSciNet were not used.
* The published Inventiones text was not compared with arXiv v1 directly (§7, item 1; the access record is
  in PRIOR_ART_SEARCH.md).

The "not found" statements are therefore bounded, not exhaustive.

## 7. Doubts and limits

1. **The published version.** All citations are to arXiv v1; the published text (Invent. Math. 243(1)
   (2026) 127–179) was not compared with it directly. Ding (§6), who cites the published version, refers to
   ISV Theorem 1.2, Props. 7.6, 7.11 and 9.11 and Lemma 8.1 under the same numbers as v1 and summarises
   their conclusions consistently with it (v1 lines 158, 1290, 1486, 1781 and 1508); for Prop. 9.11 Ding
   records `Λ ≥ d`, where v1 states `Λ_b = d`. These are summaries, not the formal statements. Theorem 1.2
   and Prop. 7.11 are used here. The other statements used, (1.7)/Prop. 2.5, Lemma 4.6, Prop. 9.3 with
   Lemmas 9.5–9.9, Cor. 9.10 and Thm 9.4, have no such cross-check; if the published text changed any of
   them, the chain must be re-checked.
2. **The constant `Λ_local`.** Prop. 9.3 and Cor. 9.10 hold with any constant for which ISV's (9.2) holds
   (PROOFS.md §0).
   * In 2D, `Λ_local = 4` is proved here (Lemma L, PROOFS.md §0.1) and is optimal. Theorem C uses it with
     small margins near its endpoints: on the `P_s` box `[872, 880]` the margin is 1.0003, smaller than the
     factor `4^s ≈ 1.0008` by which the bound of Cor. 9.10 would drop with `Λ_local = 1`. Theorem C′ needs
     only `Λ_local ≥ 1` (PROOFS.md E.6).
   * In 3D, `Λ_local = 11/2` is ISV Thm 9.4, which ISV credit to Ji (ISV ref. [24]); that proof is not
     reproduced here. Theorem B does not rest on this value alone: line B4 of the gateB_3d.py output redoes
     every `q`-box with `Λ_local = 4.73`, the earlier 3D value of Guillen–Silvestre (ISV ref. [17]) quoted at
     ISV lines 1625–1626, and passes with `Λ_{R_s} ≥ 4.2624` and `Λ_{b_col} − γ²/4 ≥ 1.9379`.
3. **Checks of the code.** The code was checked internally, including two rounds of AI-assisted adversarial
   review of the proofs and the code. In the 2D code for `q ≤ 901`, the formulas,
   the monotonicity claims and the control-variate signs were checked after the code was written.
   * That check found one gap, now closed: the symmetrised window search assumed monotone `Θ`-ranges; this
     is now verified exactly, with a fail-safe fallback (line C7).
   * The graded mesh, the Hurwitz-zeta reference `P_s`, the mixture code and the `q ≥ 901` certificate have
     not been re-implemented independently.
   * The 2D endpoints (963/640, 1459/64 and 901) depend on mesh and box size; they are certified
     endpoints, not optimal ones.
4. **2D for `q ≥ 901`.** Covered by Theorem C′, uniformly in `q`. ISV state that the hypothesis holds for
   large `q` (App. A.3, lines 1997–1999) without proof or threshold. The certified margin is 1.48×; the
   grazing-region constants of Lemma E3 are rigorous but crude (`C2 ≤ 4.07` against a float maximum of
   about 1.11).
5. **Kernel convention.** ISV's App. A.1 kernel is used on `θ ∈ (0, π)`, not symmetrised. The 3D
   certificate proves the stronger pointwise bound, which implies ISV's symmetrised (1.7).
6. **Other platforms.** The `λ`-grid nodes are binary64 values of `2^{j/k}` computed with the platform's
   `pow`. The certificates check the nodes exactly, so they remain valid on any platform, but another
   C library could change the last bit of a node and hence some printed digits; `verify.sh` compares
   such numbers semantically (README.md).
