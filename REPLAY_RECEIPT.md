# Release replay

The programs of this package were replayed once in full, from a fresh extraction of a ZIP of the frozen candidate
package, before the release was assembled. A re-check of the literature then found related work, which the paper now
credits, so the text was revised and the package frozen again. The revision changed no program, run list or reference
output, and the refrozen package was run once more with `verify.sh quick`. In both runs `verify.sh` copied the scripts to
a new work folder outside the extraction and wrote only there; the work folder's path contained a space, and neither run
used the repository tree.

## What the runs cover

These 16 files are byte-identical (SHA-256) in the replayed package, the refrozen package and this release:
`cert/fh_symbol_check.py`, `cert/gateB_3d.py`, `cert/gateC_2d.py`, `cert/gateC_ext2d.py`, `cert/gateC_kernel2d.py`,
`cert/kernel_common.py`, `cert/run_all.sh`, the four reference outputs in `cert/expected/`, `float/ext2d_probe.py`,
`float/expected/ext2d_probe.out`, `verify.sh`, `verify_compare.py` and `verify_runs.txt`.

The refrozen package differs from the replayed one in `AI_INDEX.md`, `PRIOR_ART_SEARCH.md`, `PROOFS.md`, `README.md`,
`REPORT.md`, `SHA256SUMS` and the paper (`paper/isv-power-law.tex`, `paper/refs.bib` and the PDF). This release differs
from the refrozen package only as follows. In `README.md` and `AI_INDEX.md` the file tables name the added records and
the citation gives the DOI and the repository; `README.md` and `ENVIRONMENT.md` mention the Linux runs below; one
sentence giving the version, the DOI and the repository was added to the paper's "Data and code availability"
paragraph, and the PDF was rebuilt from that source (16 pages; every label, page and reference number unchanged).
Added: this receipt, `CLAIM_BINDING.md`, `RESEARCH_GATES.json`, `requirements.txt`, `CITATION.cff`, `.zenodo.json` and
`.github/workflows/verify.yml`. `SHA256SUMS` was regenerated and lists every file except itself.

## Full replay (`verify.sh full`), before the text revision

- Package: the candidate frozen at 06:27 UTC, whose `SHA256SUMS` has SHA-256
  `37d93fc5068bd6ac27d4d0bebabdcf89abe0c970198c8b700f68dd740e2c1814` (29 files plus `SHA256SUMS`). Replayed ZIP (30
  files): SHA-256 `8919fbb47465348466553adca24616422b8456428c2cbe5dddb4eb829856fbec`.
- Started 2026-12-24T06:50:44Z; ended 2026-12-24T07:09:13Z (UTC).
- Machine: Apple M2 8 cores, 16 GB, macOS 27.3; load average 2.04 at the start. Other research jobs started during
  the run (load average 11.65 at the end); `gateC_2d` still took 1066 s, inside the range of 1030–1100 s in
  `REPORT.md`.
- Interpreter: `python --version` printed `Python 3.13.5` (CPython); python-flint 0.9.0 (FLINT 3.6.0), NumPy 2.4.4,
  SciPy 1.17.1.
- Threads: `verify.sh` sets the OpenMP, OpenBLAS, MKL, vecLib, NumExpr and FLINT thread counts to 1 and runs at most
  two scripts at a time, each as `python -I -O`.
- Command: `VERIFY_WORKDIR=<new folder outside the extraction> PYTHON=<that interpreter> ./verify.sh full`.

1. `SHA256SUMS` matched all 29 listed files before the run.
2. `./verify.sh full` exited 0 and printed `OVERALL verify: PASS (5 of 5 runs match)` after 1108 s by its own clock
   (1108.6 s for the whole command). Each run exited 0, as expected, and matched its reference output under the
   comparison of `verify_compare.py` (seconds: fh_symbol_check 0, gateB_3d 36, ext2d_probe 1, gateC_ext2d 5,
   gateC_2d 1066). A separate `cmp` of the five outputs with the reference outputs, after removing the `TIME` lines,
   found them byte-identical, and every error log was empty. Peak resident set size reported by `/usr/bin/time -l`:
   55 MB.
3. None of the 8 Python files of the package contains an `assert` statement, so no check can be disabled by
   `python -O` (`verify.sh` also refuses any).
4. The run changed no file of the extraction and wrote none there: the hashes of all 30 extracted files were
   identical before and after it.

## Quick run of the refrozen package (`verify.sh quick`)

- Package: refrozen at 08:35:11 UTC; its `SHA256SUMS` has SHA-256
  `f9102001a437cd0e269e86d72c157b99e235541c4de9b4bd2eadd577308864fd`. ZIP (30 files): SHA-256
  `65a0e7561c287b44befe86ea1b5c2c6e331b381c504e277dd4e67247f0fe2582`.
- 2026-12-24T08:46:51Z to 08:47:36Z, on the same machine with the same interpreter, thread settings and form of command
  (`verify.sh quick` in place of `full`); load average 10.81 at the start, from other research jobs.
- `SHA256SUMS` matched all 29 listed files. `./verify.sh quick` exited 0 and printed
  `OVERALL verify: PASS (4 of 4 runs match)` after 45 s. Each run exited 0 with an empty error log, and a separate `cmp`
  found each of the four outputs byte-identical to its reference output once the `TIME` lines were removed. The run
  changed no file of the extraction.

## Linux runs

The commands of the research CI (`.github/workflows/verify.yml`) were also run before release, in `python:3.13-slim`
containers on the replay machine (one CPU and 3 GB per container): a clone of a scratch commit of the release tree,
then the three steps of the workflow verbatim, namely `sha256sum -c --strict SHA256SUMS`,
`python -m pip install -r requirements.txt` and `PYTHON=python ./verify.sh quick` on a `git archive HEAD` export. One
further run replaced `quick` by `full`. The first three rows are a scratch commit of the release tree as it stood before
the text revision, which has the same programs, run list and reference outputs. The last two rows are a scratch commit of this release tree, taken before `RESEARCH_GATES.json` and the record of those two runs in this receipt were written. No program, run list or
reference output changed after any of these commits.

| Platform | Time (UTC, 24 Dec 2026) | Checksums | `verify.sh` | Seconds |
|---|---|---|---|---|
| linux/arm64 | 07:10–07:11 | 35 OK | `quick`: `OVERALL verify: PASS (4 of 4 runs match)` | 43 |
| linux/amd64, emulated | 07:11–07:13 | 35 OK | `quick`: `OVERALL verify: PASS (4 of 4 runs match)` | 82 |
| linux/arm64 | 07:14–07:31 | 35 OK | `full`: `OVERALL verify: PASS (5 of 5 runs match)` | 975 (`gateC_2d` 935) |
| linux/arm64 (final tree) | 08:59–09:01 | 35 OK | `quick`: `OVERALL verify: PASS (4 of 4 runs match)` | 44 |
| linux/amd64, emulated (final tree) | 09:01–09:03 | 35 OK | `quick`: `OVERALL verify: PASS (4 of 4 runs match)` | 96 |

- Software: CPython 3.13.18 and glibc 2.41 (Debian 13.8); python-flint 0.9.0 (FLINT 3.6.0), NumPy 2.4.4 and SciPy
  1.17.1, installed from PyPI by the second step. Images: `python:3.13-slim`, arm64 image `084a483ab8a7` (index digest
  `sha256:8ecf205d1da0963036b80808e1d91b2a92c6eb305ecf9e663b5b4934e33d0f1f`) and amd64 image `1aa6f25f1b9e`, run
  under emulation on the arm64 host.
- In every run each script exited 0 with an empty error log, and each output was byte-identical to its reference
  output once the `TIME` lines were removed. No printed digit, radius or end point differed, so the tolerances of
  `verify_compare.py` were not needed.
- The full suite has not been run on x86-64 hardware; the research CI on GitHub runs `verify.sh quick` on x86-64
  Linux.

## Other runs

- Research CI on GitHub (`.github/workflows/verify.yml`: ubuntu-24.04, Python 3.13, the versions of
  `requirements.txt` installed from PyPI) checks `SHA256SUMS` and runs `./verify.sh quick` on an export of the
  committed tree at every push. `TIME` lines are not compared.
- `ENVIRONMENT.md` and `REPORT.md` (Sections 4 and 5) give the reference versions and the producer's earlier timings.

This is a replay by the producer, not an independent reproduction.
