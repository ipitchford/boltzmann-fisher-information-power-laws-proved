# Guide to the verification package

This package proves, by written proofs and ball-arithmetic certificates, that inverse-power-law
collision kernels satisfy the condition `|γ| ≤ 2√Λ_b` of Theorem 1.2 of Imbert, Silvestre and Villani
(*On the monotonicity of the Fisher information for the Boltzmann equation*, Invent. Math. 243 (2026)
127–179, doi 10.1007/s00222-025-01376-3; arXiv 2409.01183v1, cited as ISV), for every force exponent `q > 2`
in three dimensions (for `q ≥ 7/3` this is ISV Proposition 7.11) and every `q > 3/2` in two dimensions.
In the ranges `2 < q < 7/3` (3D) and `q > 3/2` (2D), ISV supported the condition by floating-point
computation; here it is proved. In 3D, Du (arXiv:2612.36337v1, Lemma A.1, posted on 22 December 2026)
had already proved it analytically for `2 < q ≤ 3`, with the chordal Riesz kernel on `S²` (Theorem 1
with `m = 2`) as reference; the 3D certificate here is an independent proof with sharper constants,
and the 2D results are not in Du's paper. The 3D bound uses the local constant `11/2` of ISV
Theorem 9.4, whose proof ISV credit to Ji, and also holds with the older value `4.73`; the 2D
constant `4` is proved here
(Lemma 2.2). The hard-disc limit `q = ∞` is not claimed.
[The paper](paper/isv-power-law.pdf) states the results (Theorems 1–3, Corollary 4) and gives the
proofs and the computation; [PROOFS.md](PROOFS.md) gives the same proofs in plain text, with the
constants the code uses and line references to ISV; [REPORT.md](REPORT.md) lists the certified
values, the controls, the run times and the limits of the claims; and
[PRIOR_ART_SEARCH.md](PRIOR_ART_SEARCH.md) records the literature search.

Assurance: the work is computer-assisted and AI-assisted. It has been checked internally, including an AI-assisted adversarial review of the proofs and the code; it has not been peer reviewed and is not formally verified in a proof assistant.

Version 0.1.0-candidate, doi:[10.5281/zenodo.25594692](https://doi.org/10.5281/zenodo.25594692) (all versions: doi:[10.5281/zenodo.25594691](https://doi.org/10.5281/zenodo.25594691)); repository https://github.com/ipitchford/boltzmann-fisher-information-power-laws-proved; author: Anonymous (Evidence Press); unrefereed.

Notation: `s` is the exponent of the angular singularity (`s = 1/(q−1)` in 3D, `s = 1/(2(q−1))` in
2D), `γ = 1 − 4s`, `b_col` is the angular kernel, `R_s(θ) = sin(θ/2)^{−n−2s}` the chordal Riesz kernel
on `S^n`, `P_s` the kernel of `(−Δ)^s` on the circle, and `c1 ≤ b_col/b0 ≤ C2` the comparison with a
reference kernel `b0` (pointwise, or after symmetrisation `θ ↦ π − θ`).

## Names of the results

| Paper | PROOFS.md and REPORT.md | Content |
|---|---|---|
| Theorem 1 | Lemma S (Part A) | `R_s` on `S^m` is a mixture of heat kernels with a completely monotone weight; `Λ_{R_s} ≥ dΦ_s(2Λ_local)/Φ_s(2d)` |
| Lemma 2.1 | Lemma M (§0) | `Λ_{b1+b2} ≥ min(Λ_{b1}, Λ_{b2})` (not used by the certificates) |
| Lemma 2.2 | Lemma L (§0.1) | on `S¹`, ISV's inequality (9.2) holds with `Λ_local = 4`, which is optimal; Theorem 3 uses this value |
| facts (F1)–(F6) | §0 | the statements of ISV that are used; (F5) and (F6) with any constant for which (9.2) holds |
| Lemma 3.1 | Lemma A1 | Funk–Hecke symbol of `R_s` |
| Lemma 3.2 | Lemma A2 | Pick property |
| Lemma 3.3 | Lemma A3 | complete Bernstein property of `Φ_s` |
| proof of Theorem 1 | A.3, A.4 | identification of the kernel and the bound for `Λ` |
| Section 4.1–4.2 | B.1, B.2, Lemma B3 | parametrisation of `b_col`, exact forms of the ratio, `G1` in closed form |
| Lemma 4.1 | Lemma B2 (B.3) | monotonicity facts |
| Section 4.4 | Lemma B4 (B.4), B.5 | rigorous quadrature and enclosures over boxes |
| Theorem 2 | Theorem B (B.6) | 3D, `q ∈ (2, 7/3]` |
| Theorem 3(a)–(c) | Theorem C (Part C) | 2D, `q ∈ (3/2, 901]` |
| Theorem 3(d) | Theorem C′ (Part E, E.6) | 2D, every `q ≥ 901` at once |
| Lemma 7.1 | E.0 | bounds and monotonicity of `g_n` |
| Lemma 7.2 | Lemma E1 | bounds for `Θ_λ` uniform in `n` |
| Lemma 7.3 | Lemma E2 | the tail `λ ≥ Λ_*` (used with `Λ_* = 2^24`) |
| Lemma 7.4 | Lemma E3 | the grazing region `λ ≤ 1/16` |
| Lemma 7.5 | Lemma E4 | the reference `t P_s` |
| Section 7.4 | E.5 | assembly |
| Corollary 4 | §1 of REPORT.md | the hypothesis of ISV Theorem 1.2 for all these potentials |

## Claims and where each is checked

All reference outputs are in [cert/expected/](cert/expected/). Every condition is printed as a line
that starts with PASS or FAIL; a script exits with status 1 unless every condition holds, and its
last verdict line is `OVERALL ... PASS`. Balls are printed as `[c +/- r]`; other numbers are bounds
rounded outward.

| Claim | Output file and lines |
|---|---|
| Lemma A1 (Funk–Hecke symbol) for `n = 1, 2, 3`, `s ∈ {3/10, 3/5, 19/25, 9/10, 99/100}`, `ℓ = 1, …, 10` | [fh_symbol_check.out](cert/expected/fh_symbol_check.out): 150 `PASS FH` lines (closed form, quadrature and Beta sum overlap) |
| Negative control: a wrong shift in the symbol is rejected | `fh_symbol_check.out`: 45 `PASS NEGCTRL-detected FH-wrong-shift` lines |
| 3D: `Λ_{R_s} ≥ 3Φ(11)/Φ(6) ≥ 4.80193` for `s ∈ [3/4, 1]` | [gateB_3d.out](cert/expected/gateB_3d.out): `PASS B1` lines |
| 3D: the `λ`-grid is exact | `gateB_3d.out`: `PASS B2 lambda grid` |
| Theorem B / Theorem 2: `(c1/C2) Λ_{R_s} ≥ γ²/4` on each of 32 `q`-boxes covering `[2, 7/3]` | `gateB_3d.out`: 32 `PASS B3 q in [...]` lines; `SUMMARY` lines (min `c1/C2` 0.8431, `Λ_R` from 4.7897 to 5.4410, needed `c1/C2` at most 0.4136) |
| Theorem 2 with `Λ_local = 4.73` | `gateB_3d.out`: `PASS B4` |
| 3D positive controls (small-angle constant against ISV App. A.1, closed form of `∫g`, Rutherford case `q = 2` with constant 1/16) | `gateB_3d.out`: `PASS PC` lines |
| 3D negative controls NC1–NC5 | `gateB_3d.out`: `PASS NEGCTRL-detected NC1` … `NC5` |
| 2D: the `λ`-grid is exact | [gateC_2d.out](cert/expected/gateC_2d.out): `PASS C0 lambda grid` (the certified lower bound for `Λ` of the reference is printed on every box line, after `Lambda>=`) |
| 2D positive controls (Rutherford `q = 2`, closed form at `q = 3`, `Λ_R(1/2) = 2√2`, `Λ_R(1) = 4`, mixture values, `P_{1/2}`) | `gateC_2d.out`: `PASS C0 PC`, `PASS C1 PC`, `PASS C6 PC` |
| Theorem 3(b): `R_s`, symmetrised, on `[963/640, 1459/64]` | `gateC_2d.out`: 98 `PASS C2 R_s sym` and 31 `PASS C3 R_s sym` box lines; `PASS C2/C3` (range and min 0.1016 on core boxes); `EDGE C3` lines are boxes that did not certify and were halved (not failures) |
| Theorem 3(a): mixture `R_s + R_{1/2}`, pointwise, on `(3/2, 8/5]` | `gateC_2d.out`: 20 `PASS C4 mix` box lines and `PASS C4 mixture certifies every q in (3/2, 8/5]` |
| Theorem 3(c): `P_s`, symmetrised, on `[20, 901]` | `gateC_2d.out`: 61 `PASS C6 P_s sym` box lines and `PASS C6 P_s alone` (the range) |
| Theorem C (3(a)–(c) together) | `gateC_2d.out`: `PASS C2-C6 2D CLAIM` |
| The symmetrised window search never fell back | `gateC_2d.out`: `PASS C7` (301 box lists) |
| 2D negative controls NC1–NC6 (nine lines) | `gateC_2d.out`: `PASS NEGCTRL-detected NC1` … `NC6` |
| Theorem C′ / Theorem 3(d): every `q ≥ 901` | [gateC_ext2d.out](cert/expected/gateC_ext2d.out): `PASS C8.0` (exact grid) to `PASS C8.6` (regions H and G), `PASS C8.7 CLAIM` (`c1 ≥ 0.7573`, `C2 ≤ 4.0697`, `c1/C2 ≥ 0.1860`, `Λ_b ≥ 0.3721`) |
| Every region-`λ ≥ 1/16` box, the tail box included, has finite ends and non-empty `θ`- and `b`-ranges | `gateC_ext2d.out`: `PASS C8.3a` |
| Cross-check of the uniform enclosures against per-`n` enclosures | `gateC_ext2d.out`: `PASS C8.8` |
| Negative controls NC8a–NC8e | `gateC_ext2d.out`: `PASS NEGCTRL-detected NC8a` … `NC8e` |
| Floating-point behaviour of the 2D ratio for large `q` (not part of the proof) | [float/expected/ext2d_probe.out](float/expected/ext2d_probe.out) |

The analytic steps that turn these numbers into the theorems are in PROOFS.md and in Sections 2, 3,
4 and 7 of the paper: the constant `Λ_local = 4` in 2D (Lemma L), the subordination of `R_s`
(Lemma S), the parametrisation and exact forms of the kernel, the monotonicity lemmas that make
finitely many node evaluations bound whole boxes, and, for `q ≥ 901`, the bounds uniform in `n`
(Part E). The statements of ISV that are used are listed in §0 of PROOFS.md and Section 2 of the
paper; apart from the two-dimensional case of ISV Theorem 9.4, which is Lemma L, they were not
re-proved.

## Files

- [cert/kernel_common.py](cert/kernel_common.py): shared enclosures for the kernel: the function
  `g`, the integrals `I`, `Θ_λ`, `A`, `G1`, `G_{−1/2}` on a `φ`-mesh, and helpers for balls.
- [cert/fh_symbol_check.py](cert/fh_symbol_check.py): Lemma A1 (Funk–Hecke symbol) in `acb`
  arithmetic, with the wrong-shift control.
- [cert/gateB_3d.py](cert/gateB_3d.py): the 3D certificate (Theorem B), with the robustness line
  B4 and the 3D controls.
- [cert/gateC_kernel2d.py](cert/gateC_kernel2d.py): 2D kernel enclosures, the graded `φ`-mesh, the
  lower bounds for `Λ_{R_s}`, the periodised reference `P_s`, and the symmetrised comparison.
- [cert/gateC_2d.py](cert/gateC_2d.py): the 2D certificate for `q ≤ 901` (Theorem C), including the
  mixture reference `R_s + R_{1/2}` and the search for the ends of the `R_s` range.
- [cert/gateC_ext2d.py](cert/gateC_ext2d.py): the 2D certificate for every `q ≥ 901` (Theorem C′).
- [cert/run_all.sh](cert/run_all.sh): replays the four certificates in place, one at a time, each
  compared with `cert/expected/` byte for byte (TIME lines excluded); `--quick` omits
  `gateC_2d.py`.
- [cert/expected/](cert/expected/): reference outputs of the four certificates.
- [float/ext2d_probe.py](float/ext2d_probe.py) and [float/expected/](float/expected/): the
  floating-point probe (NumPy and SciPy) and its reference output.
- [verify.sh](verify.sh), [verify_runs.txt](verify_runs.txt) (the runs, their modes and expected
  exit status), [verify_compare.py](verify_compare.py) (comparison rules).
- [paper/isv-power-law.tex](paper/isv-power-law.tex), [paper/refs.bib](paper/refs.bib),
  [paper/isv-power-law.pdf](paper/isv-power-law.pdf).
- [ENVIRONMENT.md](ENVIRONMENT.md): versions, machine, timings, other platforms.
- [README.md](README.md): summary, replay and comparison policy, licences.
- [CLAIM_BINDING.md](CLAIM_BINDING.md): each claim of the paper with its evidence (output files and line
  numbers).
- [RESEARCH_GATES.json](RESEARCH_GATES.json): the prior-art searches, the sources read, the limitation
  triage, the review record and the extensions considered, as data.
- [REPLAY_RECEIPT.md](REPLAY_RECEIPT.md): the release replay (`verify.sh full`), the quick run of the
  final freeze and the Linux runs (`verify.sh quick` on arm64 and amd64, `verify.sh full` on arm64).
- [requirements.txt](requirements.txt): the pinned Python packages.
- [CITATION.cff](CITATION.cff) and [.zenodo.json](.zenodo.json): citation and archive metadata.
- [.github/workflows/verify.yml](.github/workflows/verify.yml): research CI (checksums, then
  `verify.sh quick` on a clean export, on Linux).
- [SHA256SUMS](SHA256SUMS): checksums of every other file.

The script names follow the order of the computation: A (the symbol check), B (3D), C (2D).

## Replay

```
PYTHON=/path/to/python ./verify.sh quick         # four runs, about 45 s on the reference machine
PYTHON=/path/to/python ./verify.sh full          # adds gateC_2d.py: 18–19 minutes
cd cert && PYTHON=/path/to/python ./run_all.sh   # in place, byte-exact against cert/expected/ (reference platform)
```

`verify.sh` exits 0 when every run matches the reference outputs, 1 on any mismatch and 2 on a
setup error. It runs each script as `python -I -O`, so no check can rely on `assert`, and it
refuses any script that contains an `assert` statement.
