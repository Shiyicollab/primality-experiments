# Counterexamples from the prescribed construction

This experiment searches the construction

\[
n=3,\quad q=D-1,\quad r=aD+1,\quad
aD-a+1=cp^3,\quad k=cD/8,\quad N=qr=8kp^3-1.
\]

It retains positive integers `a,c,D`, `6 | a`, `D = 8 (mod 24)`, odd `c`,
prime `p != 3`, `p` not dividing `D`, `3` not dividing `k`, and `8k < p^3`.
The published box is `a <= 1000`, `c <= 100`, `D <= 10^17`.
There is **no externally imposed upper bound on p**: these inequalities imply
`p <= 4635391`. They also imply `c^2 < a`, so only `c <= 31` can occur.

## Requirements and quick checks

Python 3.10 or later; Python standard library only. No pip packages, PowerShell,
compiler, TeX, or PDF fonts are required. Run commands from this directory:

```sh
python search.py --a-max 60 --c-max 10 --D-max 1000000 --output runs/smoke
python verify.py --directory runs/smoke
```

These fresh-run commands do not require any archived data. After downloading
and extracting the recorded results as described below, run
`python check_saved_examples.py`. This rechecks all four stored counterexamples, their exact
original recurrence values, explicit factors, and recursive primality
certificates for `p,q,r`. It does not repeat the full bounded enumeration.
The small run exercises enumeration and the independent verifier; it need not
contain a counterexample.

## Reproduce the complete search

```sh
python search.py --a-max 1000 --c-max 100 --D-max 100000000000000000 --seed 20261203 --output runs/full
python verify.py --directory runs/full
```

`--a-max`, `--c-max`, and `--D-max` are inclusive positive integer bounds;
`--seed` sets the randomized classifier's base seed. An input uses
`seed ^ N ^ (p << 16)`. Every candidate receives an exact terminal-trace test.
Search counts and values are deterministic; elapsed times depend on the machine.

The output directory **must not already exist**. This prevents replacing the
published results accidentally. The default is `runs/main`. There is no resume
mode: use a new directory for each complete run. Verification writes its check
summary and certificates into the specified run directory.

## Enumeration and decisions

For each admissible `a` and prime `p`, solve `cp^3 = 1 (mod a)` by a modular
inverse. The inequality `0 < c < sqrt(a) < a` makes the admissible residue `c`
unique. Recover `D=(cp^3+a-1)/a` and check every stated constraint exactly.
Neither primality of the factors `q,r` nor their local periods is used as a
prefilter. These properties are checked only after a counterexample is found.

Let `P_m` be the Dickson trace polynomial with parameter 1. Compute

- `S1 = P_((N+1)/4)(4) mod N`, the original terminal term;
- if `S1=0`, also compute `S0 = P_((N+1)/(4p))(4) mod N`.

A nonzero terminal term is excluded. Both zero terms trigger at most six trials
of Algorithm 1, stopping upon a definite result; six inconclusive trials trigger
Algorithm 2. `COMPOSITE_ERH` is a separate conditional search-exhaustion outcome,
never silently treated as an unconditional compositeness certificate. Since every
candidate already has explicit factors greater than 1, a direct-prime branch
or unexpected classifier output is saved and raises an error.

`verify.py` independently enumerates all `(a,c,p)` triples using direct
divisibility (without solving for `c` by an inverse), checks equality of candidate
sets, recomputes every terminal trace using a 2-by-2 matrix, and verifies the
counterexample decisions and recursive full-`t-1` primality certificates.
It is considerably more expensive than checking the four final examples alone.

## Recorded results

The full run examined **41,311,562 `(a,p)` pairs**, admitted **52,934 candidates**,
and found **four counterexamples**. Their `p` values are `142733`, `476587`,
`739493`, and `938843`. All four have `S0=S1=0`, prime `p,q,r`, and satisfy the
strict local-period conditions of the construction. The randomized algorithm
identified them as composite in 2, 2, 4, and 2 trials respectively; no fallback
to Algorithm 2 was needed. The stored search time is 21.201 seconds on the
recorded machine; it is not a portable performance guarantee.

| File | Contents |
|---|---|
| `results/candidates.jsonl` | All 52,934 candidates and terminal residues |
| `results/counterexamples.jsonl` | All four examples and random-trial records |
| `results/verified_counterexamples.json` | Verified examples including factor checks |
| `results/prime_certificates.json` | Exact recursive certificates for prime factors |
| `results/scan_summary.json`, `per_a.json` | Bounds, counts, seed, timing, per-a counts |
| `results/verification.json` | Independent complete-coverage verification |

The Git repository contains the source code and documentation; the recorded
results are supplied as **construction-results-20261203.zip** on the
[v1.0.1 release](https://github.com/Shiyicollab/primality-experiments/releases/tag/v1.0.1).
`DATA_ARCHIVE.json` gives its size and SHA-256, and the archive contains a
per-file `DATA_MANIFEST.json`. Download the archive to the repository root and,
**from the repository root**, run:

```sh
python -m zipfile -t construction-results-20261203.zip
python -m zipfile -e construction-results-20261203.zip .
python counterexamples/construction/check_saved_examples.py
```

The archive paths begin with `counterexamples/construction/results/`, so do not
extract it inside the construction directory. `check_saved_examples.py` needs
this archive first; running a new search and verifying that new directory does
not. `ORIGINAL_SOURCE_SHA256.json` records
the source hashes used for the stored experiment. The published `search.py`
differs only in the default output path and its refusal to overwrite an existing
directory; the mathematical computation is unchanged. The fixed `date` field
in the original search summary identifies the experiment design, not the wall
clock date of a new run. This is a finite search in a prescribed construction,
not a proof of global minimality among all counterexamples.
