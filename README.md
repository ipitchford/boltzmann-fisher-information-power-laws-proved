# The Imbert–Silvestre–Villani condition for inverse-power-law collision kernels in dimensions two and three: a computer-assisted proof

Release name: `boltzmann-fisher-information-power-laws-proved`

Imbert, Silvestre and Villani (*On the monotonicity of the Fisher information for the Boltzmann
equation*, Invent. Math. 243 (2026) 127–179, doi 10.1007/s00222-025-01376-3; arXiv 2409.01183)
proved that the Fisher information is non-increasing along the space-homogeneous Boltzmann flow with
collision kernel `B = |v − v*|^γ b(cos θ)` whenever `|γ| ≤ 2√Λ_b`, where `Λ_b` is the best constant in a
functional inequality on the sphere attached to the angular kernel `b` (their Theorem 1.2). For a
repulsive inverse-power-law potential with force `∝ r^{−q}` the angular kernel has no closed form.
In three dimensions ISV prove the condition for `q ≥ 7/3`; for `2 < q < 7/3` in three dimensions and
for every `q > 3/2` in two dimensions it rested on floating-point computation. This package
proves the condition in two dimensions for every `q > 3/2`, by written proofs of the analytic steps
and computer-assisted enclosures in ball (midpoint–radius interval) arithmetic, so that in the proof
of ISV Theorem 1.1 for these potentials the floating-point step is replaced by a proof; the other
results of ISV were not re-checked. In three dimensions, K. Du (arXiv:2612.36337v1, posted on
22 December 2026, Lemma A.1) proved the condition analytically for `2 < q ≤ 3`, with the chordal
Riesz kernel `sin^{−2−2s}(θ/2)` on `S²` (Theorem 1 of the paper for `m = 2`) as reference; the
certificate here is an independent, computer-assisted proof for
`2 < q ≤ 7/3` with sharper constants (`Λ_b ≥ 4.0391`, where Du's bound `1 + (13/32)(2s)^{1+2s}` is
about 2.12 at `q = 7/3`).

The work is computer-assisted and AI-assisted. It has been checked internally, including an
AI-assisted adversarial review of the proofs and the code; it has not been peer reviewed and is not
formally verified in a proof assistant.

## Results

Theorem numbers are those of the paper in `paper/`. Here `s = 1/(q−1)` in 3D and `s = 1/(2(q−1))`
in 2D, `γ = 1 − 4s`, `b_col` is the angular kernel, and `Λ_local` is a constant for which inequality
(9.2) of ISV holds: 11/2 in 3D (ISV Theorem 9.4, whose proof ISV credit to Ji) and 4 in 2D (Lemma 2.2
below).

- **Subordination of the chordal Riesz kernel** (Theorem 1). For `m ≥ 1` and `0 < s < 1`, the kernel
  `R_s(θ) = sin(θ/2)^{−m−2s}` on `S^m` is a mixture `∫_0^∞ h_t ω_s(t) dt` of heat kernels with a
  completely monotone weight `ω_s ≥ 0`. Hence, by ISV Proposition 9.3, `Λ_{R_s} ≥ dΦ_s(2Λ_local)/Φ_s(2d)`
  with `d = m + 1`, `Φ_s(μ) = R(1/2 + √(μ + (m−1)²/4)) − R(m/2)` and `R(z) = Γ(z+s)/Γ(z−s)`. For `m ≥ 2`
  the complete Bernstein step is a consequence of a theorem of Bouzeffour (Mathematics 14 (2026)
  3886, Theorem 1); the proof given here is independent and also covers `m = 1`. For `m = 2`, Du
  (arXiv:2612.36337v1, Appendix A) shows by a probabilistic argument that `R_s` is a mixture of heat
  kernels with a positive weight.
- **The constant in two dimensions** (Lemma 2.2). On the circle, inequality (9.2) of ISV holds with
  `Λ_local = 4` for every smooth even positive function, and 4 is optimal. This is the two-dimensional
  case of ISV Theorem 9.4, proved here in a few lines, so the two-dimensional results do not rely on
  the proof of that theorem. ISV Proposition 9.3 and Corollary 9.10 use Theorem 9.4 only through (9.2),
  so they hold with this constant.
- **Three dimensions, `2 < q ≤ 7/3`** (Theorem 2). `c1 R_s ≤ b_col ≤ C2 R_s` on `(0, π)` with
  `c1/C2 ≥ 0.8431`, `Λ_{R_s} ≥ 4.7897` and `Λ_{b_col} ≥ 4.0391 > 9/4 ≥ γ²/4` (the last bound is the
  smallest product of the two certified bounds on one box of exponents). With the older value
  `Λ_local = 4.73` in place of 11/2: `Λ_{R_s} ≥ 4.2624` and `Λ_{b_col} − γ²/4 ≥ 1.9379`. Du's
  Lemma A.1 covers this range analytically; this is an independent proof with sharper constants.
- **Two dimensions, every `q > 3/2`** (Theorem 3). `Λ_{b_col} > γ²/4`, with these references and
  certified constants:
  (a) `q ∈ (3/2, 8/5]`: `R_s + R_{1/2}`, pointwise, `c1/C2 ≥ 0.6981`;
  (b) `q ∈ [8/5, 1459/64]`: `R_s`, symmetrised, `c1/C2 ≥ 0.0907`;
  (c) `q ∈ [20, 901]`: `P_s`, the kernel of `(−Δ)^s` on the circle, symmetrised, `c1/C2 ≥ 0.1244`;
  (d) every `q ≥ 901`, by one computation valid for all such `q` at once: `c1 ≥ 0.7573` and
  `C2 ≤ 4.0697` against `P_s/(q−1)`, so `c1/C2 ≥ 0.1860` and `Λ_{b_col} ≥ 0.3721 > 1/4 > γ²/4`.
  Parts (a)–(c) use `Λ_local = 4` (Lemma 2.2); part (d) needs only `Λ_local ≥ 1`. The hard-disc limit
  `q = ∞` itself is not claimed.
- **The hypothesis of ISV Theorem 1.2** (Corollary 4) holds for every inverse-power-law potential
  with `q > 2` in 3D and `q > 3/2` in 2D.
- **Reading of ISV Proposition 2.5.** Its statement is printed as an equality `Λ_b = c1Λ0/C2`; the
  proof gives the inequality `Λ_b ≥ c1Λ0/C2`, which is the form used here (paper, footnote 1).

Not claimed: priority for the three-dimensional result or for the case `m = 2` of Theorem 1 (Du,
above); a re-check of the other steps of ISV; the subordination of `b_col` itself; optimal
constants or optimal end points of the ranges; the hard-disc kernel; a formal verification in a
proof assistant. All references to ISV are to arXiv v1, and the published text was not compared
with it directly. W. Ding (Zenodo, 2026), who cites the published version, refers to five of the ISV
results under the same numbers as v1 and summarises their conclusions consistently with it; two of
them are used here (REPORT.md §7).

## Checking the results

Requirements: bash, Python 3.9 or later with python-flint 0.9.0, and NumPy and SciPy for the
floating-point probe. The reference versions are listed in `ENVIRONMENT.md`.

```
PYTHON=/path/to/python ./verify.sh quick    # four runs: about 45 s on the reference machine
PYTHON=/path/to/python ./verify.sh full     # adds the 2D certificate for q <= 901: 18–19 minutes
```

`verify.sh` copies the scripts to a new work folder (`VERIFY_WORKDIR`, or a fresh temporary
folder), runs them single-threaded, at most two at a time, as `python -I -O` (so no check can
depend on `assert`; it refuses any script that contains an `assert` statement), and compares the
results with the reference outputs in `cert/expected/` and `float/expected/`. The comparison
(`verify_compare.py`) is semantic, and it never accepts a changed verdict:

- exit statuses must match (0 for every run in this package);
- a certificate must print no line starting with FAIL, and its last verdict line must be
  `OVERALL ... PASS`;
- the output must have the same lines as the reference, in the same order, once every number is
  masked, so every verdict, label and key is identical; lines starting with TIME (timings) are
  ignored;
- ball enclosures `[c +/- r]` must intersect the reference balls;
- integers and rationals `p/q` (for example the end points of the boxes in `q`) must be equal;
- decimals, which are bounds rounded outward or printed values, must agree to one unit in the
  last printed digit; a difference of that size can change a reported bound by one unit in its
  last digit, but never a verdict;
- in the floating-point probe, which is not part of the proof, decimals may also differ by a
  relative 1e−3, and the grid positions printed after the word "theta" are not compared;
- a number that does not parse (such as `nan`) never matches.

It exits 0 when every run matches, 1 on any mismatch and 2 on a setup error. Nothing in the
package is modified or deleted.

`cert/run_all.sh` re-runs the four certificates in place (it writes a new `cert/runs/<UTC stamp>/`
folder) and requires each output to equal the file in `cert/expected/` byte for byte, apart from
lines starting with TIME. That holds on the reference platform; elsewhere the last digits of some
printed bounds can differ (see `ENVIRONMENT.md`), so `verify.sh` is the replay to use on other
platforms.

Before release, the commands of the research CI were also run in Linux containers (`python:3.13-slim`: CPython
3.13.18, glibc 2.41): `verify.sh quick` passed on arm64 and, under emulation, on amd64, and `verify.sh full` passed
on arm64. Apart from the `TIME` lines every output was byte-identical to its reference output, so the tolerances
above were not needed (`REPLAY_RECEIPT.md`).

## Contents

| Path | What it is |
|---|---|
| `paper/` | The paper: LaTeX source (bibliography embedded), `refs.bib`, and the PDF |
| `PROOFS.md` | Written proofs of every analytic step, in plain text, with the constants used by the code and line references to ISV |
| `REPORT.md` | Results with certified values, controls, run times, the prior-art record in brief, and limitations |
| `PRIOR_ART_SEARCH.md` | Record of the prior-art search: sources, queries, times, counts and the works read |
| `cert/` | Certificate code (python-flint arb): `fh_symbol_check.py` (Lemma 3.1), `gateB_3d.py` (Theorem 2), `gateC_2d.py` with `gateC_kernel2d.py` (Theorem 3(a)–(c)), `gateC_ext2d.py` (Theorem 3(d)), `kernel_common.py` (shared enclosures); `run_all.sh`; `cert/expected/` (reference outputs) |
| `float/` | `ext2d_probe.py`, a floating-point probe of the 2D ratio for large `q` (NumPy and SciPy; not part of the proof), and its reference output in `float/expected/` |
| `verify.sh`, `verify_runs.txt`, `verify_compare.py` | Replay and comparison |
| `ENVIRONMENT.md` | Reference software versions, machine, timings and other platforms |
| `AI_INDEX.md` | Guide: the names of the results in each file, the claims with their output lines, the files, and the replay commands |
| `CLAIM_BINDING.md` | Each claim of the paper, with the evidence in this package that supports it (output files and lines) |
| `RESEARCH_GATES.json` | Machine-readable record of the prior-art searches, the sources read, the limitations, the review and the extensions considered |
| `REPLAY_RECEIPT.md` | Record of the release replay (`verify.sh full`), of the quick run of the final freeze and of the Linux runs (`verify.sh quick` on arm64 and amd64, `verify.sh full` on arm64) |
| `requirements.txt` | The pinned Python packages: python-flint 0.9.0, and NumPy and SciPy for the floating-point probe |
| `CITATION.cff`, `.zenodo.json` | Citation and archive metadata |
| `.github/workflows/verify.yml` | Research CI: checks `SHA256SUMS`, installs `requirements.txt` and runs `verify.sh quick` on a clean export, on Linux |
| `LICENSE-TEXT`, `LICENSE-CODE`, `licences/` | Licences |
| `SHA256SUMS` | SHA-256 checksums of every other file |

## Licences

Everything in this package except the programs and the licence texts is dedicated to the public
domain under CC0-1.0 (`LICENSE-TEXT`): the paper, the documentation, the reference outputs and the
metadata files. The programs (the `.py` and `.sh` files in `cert/` and `float/`, `verify.sh` and
`verify_compare.py`) are released under the MIT licence (`LICENSE-CODE`). The fonts embedded in
the PDF keep their own licences: Latin Modern under the GUST Font License, and the AMS fonts (the
symbol fonts MSAM10 and MSBM10 and the Euler Fraktur font EUFM10) under the SIL Open Font License
1.1 (`licences/`). Cited works keep their own rights.

## Citation

Anonymous (2026). *The Imbert–Silvestre–Villani condition for inverse-power-law collision kernels
in dimensions two and three: a computer-assisted proof.* Evidence Press, version 0.1.0-candidate (unrefereed).
Zenodo. doi:[10.5281/zenodo.25594692](https://doi.org/10.5281/zenodo.25594692) (all versions: doi:[10.5281/zenodo.25594691](https://doi.org/10.5281/zenodo.25594691)).
Paper and verification package `boltzmann-fisher-information-power-laws-proved`: https://github.com/ipitchford/boltzmann-fisher-information-power-laws-proved.
