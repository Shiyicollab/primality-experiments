# Reproducible primality experiments

[中文使用导航](README_zh.md)

Source code, exact inputs, recorded results, and reproduction instructions for
counterexample searches and primality tests for `N = 2^s p^n R - 1`.
The counterexample searches concern the original terminal-congruence criterion
for `N = 8 k p^n - 1`; the efficiency experiments concern the paper's algorithms
under `R < B(F)`, where `F = 2^s p^n`.

## Choose an experiment

| Directory | Experiment | Included results |
|---|---|---|
| [counterexamples/construction](counterexamples/construction/README.md) | Search the prescribed factor construction, with bounds on a, c, D | All 52,934 candidates; four independently verified counterexamples |
| [counterexamples/bounded](counterexamples/bounded/README.md) | Search bounded p/n/k ranges and all admissible inputs with N at most 10^17 | Three complete search summaries and coverage records; full large records in the data attachment |
| [benchmarks](benchmarks/README.md) | Exhaustive small inputs, stratified scale inputs, and large integers | 20,129 + 10,080 + 30 parameter instances, exact inputs, three timing repetitions, certificates, tables and figures |

The directory READMEs give exact parameter rules, commands, outputs, dependencies,
and the scope of verification. Counts from different parameter ranges may overlap;
do not add them to claim a total number of distinct integers.

## Get started

Clone the repository, or use **Code > Download ZIP**, then open a terminal in the
repository directory. Python 3.12 is recommended. The construction search uses
only the Python standard library. The bounded search additionally needs
PowerShell 7.4+ (`pwsh`) with .NET 8+; the benchmark computation needs `gmpy2==2.3.2`.

Source code and documentation are in Git. Download all three result archives from
[release v1.0.0](https://github.com/Shiyicollab/primality-experiments/releases/tag/v1.0.0)
into the repository root. Before checking saved results, extract them as follows:

```sh
python -m zipfile -e construction-results-20261203.zip .
python -m zipfile -e benchmark-results-20261201.zip .
python -m zipfile -e bounded-results-20261203.zip counterexamples/bounded
```

The archives intentionally use the two extraction destinations shown above.
Archive SHA-256 checksums are listed in the release description. The construction
and bounded-search archives also include per-file manifests. Fresh counterexample
searches do not require archived data. Then check the downloaded source and saved results:

```sh
python verify_archive.py
python counterexamples/construction/check_saved_examples.py
python -m pip install -r benchmarks/requirements.txt
python -B benchmarks/smoke_test.py
```

`verify_archive.py` checks the source and documentation file hashes. The next command checks
the four actual counterexamples, including exact factor-primality certificates.
The benchmark smoke check reconstructs all small inputs and exercises both
arithmetic backends. These quick checks do not repeat the long searches or
all large-number certificate checks.

For the bounded-search smoke check, run from `counterexamples/bounded`:

```sh
python run.py --small-check --workers 2 --output runs/smoke
python verify.py --results runs/smoke --deep-small
```

Use the module READMEs for full searches, independent result verification,
rerunning measurements in a new directory, and rebuilding reports. Preserve
the supplied results: new runs must use separate output directories. The
benchmark runner supports resumption of completed input IDs; the two
counterexample searches require a fresh output directory.

## Complete bounded-search records

The `bounded-results-20261203.zip` data attachment contains all 36 original
bounded-search result files (about 1.03 GB uncompressed), including the large
per-input decision logs. Its SHA-256 is

```text
b6925b2cd8dea7a26e49051bbe0719824634888060477043431e15c0cad19468
```

See [the bounded-search guide](counterexamples/bounded/README.md) for extraction
and complete verification. The code is usable without this attachment. The attachment supplies the
summary records and every saved large decision.

## Interpretation

* The bounded searches found no counterexamples in their stated ranges. This
  does not prove a global minimality claim or the original criterion.
* The construction search found four counterexamples and supplies exact evidence.
* Efficiency measurements are conditional on the explicit sampling rules and
  implementation. They do not establish a complexity exponent or a uniform
  search-length bound. The small corpus counts parameter instances; repeated N
  values with different p are identified in the documentation.
* Six inconclusive randomized trials remain **INCONCLUSIVE**. They are not
  silently counted as composite decisions. Deterministic search exhaustion uses
  the ERH hypothesis stated in the paper; exact returned certificates are checked
  independently.
* Seeds and exact inputs permit replication of mathematical computations.
  Wall-clock timings depend on hardware, Python/GMP versions and scheduling.

## Files and versions

`SHA256SUMS.txt` covers the distributed code and documentation.
The benchmark archive includes recorded validation results; the two counterexample
archives include per-file manifests. After extraction, the `report/` subdirectory
under `benchmarks` includes readable PDF reports, editable LaTeX, and vector
figures; TeX is needed only to rebuild those PDFs, not to run the algorithms.
The manuscript itself is distributed separately from this code repository.

When citing or reproducing the experiments, record this repository URL and the
Git commit or release used, in addition to the paper citation.
