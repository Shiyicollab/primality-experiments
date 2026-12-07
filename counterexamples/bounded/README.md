# Counterexample searches over bounded parameter ranges

These searches test `N = 8 k p^n - 1`, where `p` is prime, `p != 3`, `n > 2`,
`k > 0`, `3` does not divide `k`, and `8k < p^n`. Unlike the construction search,
they enumerate all admissible parameter tuples in each prescribed range and
do not impose a factorization pattern on `N`. The prime `p=2` is included.

## Requirements

- Python 3.10 or later, using only its standard library.
- PowerShell 7.4 or later, with .NET 8 or later and `UInt128` support. The command
  must be `pwsh`, **not** Windows PowerShell 5.1 (`powershell.exe`). PowerShell
  compiles the two C# files with `Add-Type`; a separate C# build project is not
  needed.

The experiments and release smoke checks were run on Windows. The launcher
discovers `pwsh` on PATH and uses relative source paths. Other operating systems
with the stated dependencies have not been validated here. To select an explicit
PowerShell executable, append `--pwsh /path/to/pwsh` (or a quoted Windows path).

## Quick reproducibility check

From this directory:

```sh
python run.py --small-check --workers 2 --output runs/smoke
python verify.py --results runs/smoke --deep-small
```

This runs three reduced ranges: the rectangle with `p <= 43`, the `n=3` all-k
range with `p <= 43`, and the complete number bound `N <= 10^8`. In the last
case, the sieve is built through `p=233` and the exact inequality decides the
admissible primes. All original constraints still apply. Deep verification
checks every small input again with unsieved modular powers and trial division,
as well as the complete interval coverage and all generated certificates.

## Complete experimental ranges

| Case | Exact range | Admissible tuples | Terminal zero | Both adjacent terms zero | Counterexamples |
|---|---|---:|---:|---:|---:|
| `rectangle` | `3 <= n <= 5`, `p <= 200000`, `k <= 500` | 18,016,473 | 546,524 | 111 | 0 |
| `all_k` | `n=3`, `p <= 1000`, all admissible k | 3,041,760,986 | 117,785,217 | 161,628 | 0 |
| `number_bound` | `N <= 10^17`, all admissible parameters | 2,693,492,881 | 109,032,448 | 1,178,512 | 0 |

For each `(p,n)`, the upper bound on `k` is `floor((p^n-1)/8)`, additionally
intersected with the `k` cap or `floor((N_max+1)/(8p^n))` when applicable.
Multiples of 3 are omitted. In the number-bound case the bounds on `p,n` come
from `8p^n-1 <= N_max`; all final boundary decisions use exact integers.

Run all three cases, sequentially, with up to 12 workers per case:

```sh
python run.py --workers 12 --output runs/full
python verify.py --results runs/full
```

Or run one case and verify it:

```sh
python run.py --case number_bound --workers 12 --output runs/number-bound
python verify.py --results runs/number-bound
```

Replace `number_bound` with `rectangle` or `all_k` as needed. `--workers` accepts
1 through 64; fewer workers may be appropriate for a smaller machine. The
output directory must not already exist, and there is no resume mode. Each
case starts independently and never reuses the other cases' computed results.
Full results require approximately 1 GB of disk space. There is no command-line
arbitrary bound parameter: the named presets and their small versions are
defined near the start of `ParallelScanner.Run` in `ParallelScanner.cs`. To
explore other ranges, change those exact integer constants (including a safe
prime bound for the number-bound case), run into a new directory, and verify
that directory. Such a run is distinct from the stored paper experiment.

## Mathematical flow and acceleration

The scanner splits each k range into blocks of at most 786,432 integers. Its
segmented sieve discards an input only when a local trace/order condition proves
that the original terminal term is nonzero modulo a known prime divisor.
Having a small factor alone is **not** grounds for discarding an input.
Large powers beyond 64 bits use exact `BigInteger` arithmetic.

The terminal trace is `P_((N+1)/4)(4) mod N`. If it is zero, the predecessor is
`P_((N+1)/(4p))(4) mod N`. A nonzero predecessor gives the direct certificate;
for odd p its pair is `(4,2)`. The separate p=2 case uses its 2-power order
bound. When both terms vanish, Algorithm 1 runs at most six times, stopping at
a definite result; otherwise Algorithm 2 is used. A conditional exhaustion
outcome is named `COMPOSITE_ERH`, never merged with unconditional certificates.

The classifier's base seed is 20261130 and each input uses
`seed ^ N ^ (p << 16)`, independently of task completion order. Multithreading
can change JSONL row order and wall-clock times, while the input set and
mathematical outputs remain the same.

The independent verifier checks that all `(p,n)` specifications and all k
intervals are covered exactly once; verifies every hybrid decision certificate;
and independently recomputes the saved direct-certificate samples. Full-run
verification does **not** independently re-evaluate every input removed by the
sieve or every direct certificate. The additional `--deep-small` mode performs
that kind of exhaustive unsieved comparison on the reduced ranges only.

## Saved results and large data

`results/main/experiment_results.json` contains all three aggregate results.
Each case has `case_summary.json`, `timing.json`, `verification.json`, and a
`scan` directory containing counts, block coverage, certificate samples, and
the empty counterexample file. The recorded complete case times were 12.95,
307.99, and 269.25 seconds respectively on the recorded 12-worker Windows
environment. Times include startup, C# compilation, scanning, classification,
and file writing; independent verification is measured separately.

The Git repository contains source code and documentation; **all recorded
results**, including the summaries described above, are supplied separately in
**bounded-results-20261203.zip** on the
[v1.0.0 release](https://github.com/Shiyicollab/primality-experiments/releases/tag/v1.0.0).
`DATA_ARCHIVE.json` gives its size and SHA-256. `LARGE_DATA_FILES.json` additionally
identifies the three largest JSONL files. The archive contains the full
`results/main/` tree and `DATA_MANIFEST.json` with per-file hashes. Download it to
the repository root and, **from the repository root**, run:

```sh
python -m zipfile -t bounded-results-20261203.zip
python -m zipfile -e bounded-results-20261203.zip counterexamples/bounded
python counterexamples/bounded/verify.py --results counterexamples/bounded/results/main
```

Unlike the construction archive, this archive's paths begin with `results/main/`;
therefore its extraction destination is `counterexamples/bounded`, not the
repository root. This verifier writes fresh check summaries into the selected result directory;
copy the directory first if the original verification timings must be kept.
Alternatively, a new complete run reconstructs all omitted JSONL files without
requiring a data download. No omitted data file is needed for the smoke test.

All eight computational source files are preserved byte-for-byte from the
recorded experiment; `ORIGINAL_SOURCE_SHA256.json` and the stored session bind
them to the results. The original fixed `date` metadata identifies the
experiment design; `timing.json` records actual start/end UTC timestamps.
Legacy report/PDF/ZIP generators are not required and are not included.

Counts refer to parameter tuples `(p,n,k)`, not necessarily distinct N. Finding
no counterexample in these finite ranges does not prove the original claim,
nor does it establish global minimality of a known counterexample. The three
ranges in this directory are counterexample searches; they are separate from
the three efficiency-benchmark corpora elsewhere in the repository.
