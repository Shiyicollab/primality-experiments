# Primality experiments for R < B(F)

[中文说明](README_zh.md)

The source in this directory and the matching release data attachment provide
a self-contained implementation and archive of the three efficiency experiments
for `N = 2^s p^n R - 1`, `F = 2^s p^n`,
`B(F) = 6F-1` if `F = 1 (mod 3)`, and `6F-5` otherwise. Inputs satisfy
`p >= 5` prime, `n >= 1`, `s >= 2`, `0 < R < B(F)`, and `gcd(R,6p)=1`.
The deterministic exhaustive-search conclusion uses the paper's stated ERH
hypothesis; a returned certificate is checked separately. The code is research
software, and the finite measurements do not establish asymptotic complexity.

## Download the archived data first

The Git repository contains code and instructions. The exact input/result data,
tables, and reports are distributed in the **`benchmark-results-20261201.zip`**
attachment on [release v1.0.0](https://github.com/Shiyicollab/primality-experiments/releases/tag/v1.0.0).
[Download the benchmark attachment](https://github.com/Shiyicollab/primality-experiments/releases/download/v1.0.0/benchmark-results-20261201.zip)
and save it in the repository root (the directory containing `benchmarks/`).
The attachment is about 23.8 MB and its SHA-256 is:

```text
f84a7bf1f3c4af42fd031bd90d5b3f4016b7124ac6fee184fd6f895694bf2f81
```

Extract **from the repository root**, not from inside `benchmarks/`:

```sh
python -m zipfile -e benchmark-results-20261201.zip .
cd benchmarks
```

This creates `benchmarks/data/`, `benchmarks/tables/`, and `benchmarks/report/`.
The archive contains these `benchmarks/...` prefixes already. Extraction into
a directory with edited data will overwrite matching files; use a fresh clone
or preserve your own runs first. All commands below assume that this extraction
has been completed, including `smoke_test.py`, `verify_results.py`,
`analyze_results.py`, and `prepare_run.py`.

## Install and quick check

Use Python 3.12 and a virtual environment; after extracting the data, from
the `benchmarks` directory:

```sh
python -m pip install -r requirements.txt
python -B smoke_test.py
```

The measured environment was Python 3.12.14, gmpy2 2.3.2 / GMP 6.3.0,
Windows 11, Intel Core i7-14700. The Python scripts use portable paths and do not
depend on the author's workstation. Only gmpy2 is required for computation;
the PDF build additionally needs `pdflatex`, `xelatex`, and TeX packages
including `ctex`, `pgfplots`, and `placeins`. No binary dependencies are bundled.

## What the three corpora contain

| Corpus | Parameter instances | Prime | Composite | Selection |
|---|---:|---:|---:|---|
| Small exhaustive | 20,129 | 2,404 | 17,725 | All admissible R in 24 families |
| Scale and strata | 10,080 | 1,666 | 8,414 | 180 families, 56 inputs per family |
| Large integers | 30 | 15 | 15 | Three parameter regimes, ten inputs each |

The small corpus has 19,814 distinct integers because one N can occur with
different p. All three corpora together have 30,239 parameter instances and
29,924 distinct integers. The same inputs are tested by both algorithms;
three timing repetitions and inconclusive outcomes are not additional inputs.

* **Small:** all `p in {5,7,11,13}`, `n in {1,2}`, `s in {2,3,4}`, and all
  admissible R. No small-factor filter or primality quota. All N have 5–26 bits,
  so exact trial division supplies reference labels. The generator reproduces
  all archived inputs and random seeds without reading an earlier experiment.
* **Scale:** target bit lengths 128, 256, 512, 1024, 2048, 4096. Each target has
  20 small-p families (`p in {5,17,101,1009}` and `s in {2,3,4,8,16}`) and ten
  large-p/small-n families (`n in {1,2}` and the same s). Thus exactly one third
  of families and inputs are in the large-p group. Each family has 30 uniform
  admissible R, 18 balanced inputs (three primes and three composites in each
  of `[F/4,F/2)`, `[F,2F)`, `[5F,B(F))`), and eight admissible R nearest B(F)
  from below. Only the balanced part excludes prime factors at most 10,000.
  These parts contain 5,400, 3,240, and 1,440 inputs respectively.
* **Large:** small p/large n, intermediate, and large p/small n each contribute
  five primes and five composites. Actual N sizes are 8,189–32,773 bits.
  All roughly 32,768-bit inputs are composites; prime inputs reach 16,386 bits.
  R is drawn uniformly in the prescribed band, conditioned on admissibility,
  uniqueness, the sieve to 10,000, and the prime/composite quota. Composites
  carry independently checked strong Miller–Rabin witnesses; no shared factor
  is imposed. Selection does not use measured runtime, search length, or exit
  branch. Exact profiles are in `design.py` and the report.

Large parameter primes p have exact recursive Pocklington certificates.
Probable-prime filtering is only a selection aid; every final PRIME result
is rechecked with an independent scalar Dickson recurrence. Composites have
proper factors or explicit strong Miller–Rabin witnesses. These independent
checks are outside algorithm timing.

## 1. Verify the archived results (no benchmark rerun)

```sh
python -B verify_results.py
```

This requires all three complete corpora. It checks exact inputs, family counts,
parameter-prime certificates, prime certificates, composite evidence,
stored timing summaries, search counts, and the fifteen large-composite
Miller–Rabin witnesses with a separate GMP interface. It writes
`data/verification.json`; it does not replace algorithm timings. Large
certificate checks can take time. `smoke_test.py` is the fast initial check.
`check_implementation.py` additionally checks small cases, Dickson recurrences,
the two arithmetic backends, and parameter-certificate regression cases.

## 2. Recompute tables, figures, and the archived report

After successful verification, with the supplied archived measurements:

```sh
python -B analyze_results.py
python -B build_figures.py
python -B build_report.py
python -B compile_reports.py
```

The first command writes CSV/JSON summaries in `tables/`; the next two write
LaTeX in `report/`; the final command compiles vector figures and both reports.
The supplied PDFs can be read without installing TeX. The report generator
contains narrative describing the archived machine, dates, and repeatability
study. It is intended to reconstruct this archive; after timing on a different
machine, use the CSV summaries and update that narrative before publishing a
new report. Do not silently combine new timings with the historical report text.

## 3. Rerun measurements in a separate directory

Keep the archive intact. This helper refuses an existing destination and copies
code, fixed inputs, design, and parameter certificates, but no measured results
or historical environment metadata:

```sh
python -B prepare_run.py --output ../benchmark-rerun
cd ../benchmark-rerun
python -B run_experiments.py run --suite small --repeats 3
python -B run_experiments.py run --suite scale --repeats 3
python -B run_experiments.py run --suite large --repeats 3
python -B verify_results.py
python -B analyze_results.py
```

Run timings sequentially, with no competing heavy workloads. A new
`data/environment.json` records the current environment and UTC date. Existing
completed IDs are skipped, so the same command resumes interrupted work.
Do not change hardware or software midway through one results file. If a
process is killed while writing a line, back up the file and remove only the
truncated last JSONL line before resuming; complete lines remain usable.
The publication verifier expects three repetitions. `--backend python`
is available for comparisons but creates separate result files; the publication
analysis reads the `gmp` results. Exact elapsed times are not reproducible across
machines or operating-system scheduling.

For an optional repeatability diagnostic, `python -B followup_timing.py`
retimes three fixed scale inputs and records them separately; it never replaces
the main timings or increases the corpus count.

## Regenerate inputs

From the archived directory, create another clean workspace:

```sh
python -B prepare_run.py --output ../benchmark-regenerated --regenerate-inputs
cd ../benchmark-regenerated
python -B run_experiments.py generate --suite small
python -B run_experiments.py generate --suite scale
python -B run_experiments.py generate --suite large
```

Then run the three measurement commands above. Generation can be much slower
than verification, especially when finding large prime inputs. Cached exact
parameter certificates fix the selected p values. To also regenerate those
parameters, start with a separate workspace and remove its copied
`data/parameter_certificates.json` before any generation. This does not change
the archive. Seeds and admissibility rules are fixed; versions and the
probable-prime screening implementation can influence the candidate sequence,
so the supplied exact inputs are the definitive reproducibility reference.
`pipeline.py` sequentially generates and times the large and scale corpora;
small generation and timing remain explicit commands.

## Timing and algorithm interpretation

Each input/algorithm is timed three times with `perf_counter_ns` and process
CPU time. Order alternates. Each repetition resets the random generator to the
same stored seed, so the repetitions replay one path of **at most six trials**,
not eighteen independent trials. The randomized wrapper stops immediately on
a decisive result and retries only INCONCLUSIVE. Six inconclusive trials remain
INCONCLUSIVE; there is no deterministic fallback. Seed initialization is outside
timing, actual random draws are inside timing. Input generation, parameter-prime
proofs, independent validation, file writes, and report building are excluded.

Each input's reported time is the median of its three repetitions. Group medians
are medians of those input medians. Reported sums for large inputs sum the
per-input medians. On the fifteen archived large composites, deterministic is
faster in 13 cases and decides all 15; the randomized wrapper remains undecided
on all 15. On all fifteen large primes the randomized wrapper is faster.
These are sample-specific observations, not a universal speed guarantee.

The verifier follows the theorem's indices:
`P_{L/(4p)}(x)=2*z0`, `P_{L/4}(x)=2*v0`. The deterministic lexicographic search
counts every visited pair, including skipped pairs. A search exhaustion result
is recorded as `COMPOSITE_ERH` rather than hiding its conditional status.

## Files and exact arithmetic

* `algorithms.py`: both algorithms, branch/count instrumentation, scalar verifier.
* `run_experiments.py`, `design.py`, `prime_certificates.py`: inputs, timing,
  sample rules, and parameter-prime proofs.
* `data/*_inputs.jsonl`: exact integers, seeds, and reference evidence.
* `data/*_gmp_results.jsonl`: outputs, certificates, search counts, and all timings.
* `data/environment.json`, `data/small_legacy_environment.json`: archived environments.
* `tables/small_inputs.csv`, `small_families.csv`, `small_summary_by_p.csv`:
  exhaustive records and summaries.
* `tables/large_timing_compact.csv`: readable thirty-row timing table;
  `large_inputs.csv` also contains complete large integers.
* `report/experiment_report_zh.pdf`: detailed Chinese report;
  `experimental_section_standalone.pdf`: English experiment section.

Read long integer CSV columns as strings, not spreadsheet floating-point
numbers. JSONL is the authoritative exact data. `R_over_F` is a display
approximation; test the strict bound using exact `B_minus_R > 0`.
Publication preparation changes dependency loading and environment metadata,
adds safe workspace preparation and a smoke test, and makes complete verification
fail when a corpus is missing. The mathematical algorithms and all six raw
input/result JSONL files are preserved unchanged.
