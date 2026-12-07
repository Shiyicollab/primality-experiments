"""Exhaust the article's n=3, q=D-1, r=aD+1 parameter construction.

Default box: 1<=c<=100, 1<=a<=1000, 1<=D<=10^17.
Retain 6|a, D=8 (mod 24), c odd, p prime !=3, p does not divide D,
aD-a+1=cp^3, k=cD/8, 3 does not divide k, and 8k<p^3.
No cofactor primality test or local-period test is used to discard candidates.
Every admitted tuple receives an exact original terminal-trace calculation.
"""

import argparse
from collections import Counter
import hashlib
import json
from math import gcd
from pathlib import Path
import platform
import sys
from time import perf_counter

from article_algorithms import dickson, hybrid_test, power, primes_up_to

ROOT = Path(__file__).resolve().parent


def icbrt(value):
    """Exact floor cube root, with no floating-point boundary decisions."""
    if value < 0:
        raise ValueError("nonnegative input required")
    lo, hi = 0, 1 << ((value.bit_length()+2)//3)
    while lo+1 < hi:
        mid = (lo+hi)//2
        if mid**3 <= value:
            lo = mid
        else:
            hi = mid
    return lo


def run(a_max=1000, c_max=100, D_max=10**17, seed=20261203, output="runs/main"):
    started = perf_counter()
    output = Path(output)
    output.mkdir(parents=True, exist_ok=False)
    effective_a_max = a_max-a_max % 6
    effective_D_max = D_max-(D_max-8) % 24
    if effective_a_max < 6 or effective_D_max < 8 or c_max < 1:
        raise ValueError("empty parameter box")
    p_max = icbrt(effective_a_max*(effective_D_max-1)+1)
    primes = [p for p in primes_up_to(p_max) if p >= 5]
    counts = Counter()
    timings = Counter()
    per_a = []
    hits = []
    digest = hashlib.sha256()
    candidates_path = output / "candidates.jsonl"
    hits_path = output / "counterexamples.jsonl"
    with candidates_path.open("w", encoding="utf-8") as candidates, \
         hits_path.open("w", encoding="utf-8") as found:
        for a in range(6, effective_a_max+1, 6):
            before = counts.copy()
            upper = a*(effective_D_max-1)+1
            for p in primes:
                p3 = p*p*p
                if p3 > upper:
                    break
                counts["a_p_pairs"] += 1
                if a % p == 0:
                    counts["p_divides_a"] += 1
                    continue
                # cp^3=1 (mod a); 0<c<sqrt(a)<a makes this c unique.
                c = pow(p, -3, a)
                if c > c_max or c % 2 == 0 or c % 3 == 0 or c*c >= a:
                    counts["c_rejected"] += 1
                    continue
                counts["a_c_p_integral_D"] += 1
                numerator = c*p3+a-1
                assert numerator % a == 0
                D = numerator//a
                if D > D_max or D < 1 or D % 24 != 8:
                    counts["D_bound_or_residue_rejected"] += 1
                    continue
                if D % p == 0:
                    counts["p_divides_D_rejected"] += 1
                    continue
                k = c*D//8
                assert 8*k == c*D
                if not (k > 0 and k % 3 and 8*k < p3):
                    counts["original_constraints_rejected"] += 1
                    continue
                q, r = D-1, a*D+1
                N = q*r
                assert q > 1 and r > 1 and N == 8*k*p3-1
                counts["admissible_candidates"] += 1
                if gcd(q, r) > 1:
                    counts["candidates_with_non_coprime_factors"] += 1
                tuple_text = f"{a},{c},{p},{D}\n"
                digest.update(tuple_text.encode("ascii"))
                tick = perf_counter()
                S1 = dickson(2*k*p3, 4, N)
                timings["terminal_trace_seconds"] += perf_counter()-tick
                row = {"a": a, "c": c, "p": p, "n": 3, "D": D,
                       "k": k, "q": q, "r": r, "N": N, "S1": S1}
                if S1 != 0:
                    counts["terminal_nonzero"] += 1
                    row["route"] = "TERMINAL_NONZERO"
                else:
                    counts["terminal_zero"] += 1
                    tick = perf_counter()
                    S0 = dickson(2*k*p*p, 4, N)
                    timings["previous_trace_seconds"] += perf_counter()-tick
                    row["S0"] = S0
                    if S0 != 0:
                        row["route"] = "DIRECT_CERTIFICATE_CONFLICT_WITH_KNOWN_FACTORS"
                        row["certificate"] = {"x": 4, "y": 2}
                        counts["direct_certificate_conflicts"] += 1
                    else:
                        counts["both_zero"] += 1
                        tick = perf_counter()
                        decision = hybrid_test(N, p, seed=seed, trials=6)
                        timings["hybrid_seconds"] += perf_counter()-tick
                        row["route"] = decision["method"]
                        row["hybrid"] = decision
                        counts[decision["method"]] += 1
                        counts["random_trials"] += len(decision.get("random_trials", []))
                        if decision["status"] != "COMPOSITE":
                            counts["unexpected_hybrid_outputs"] += 1
                    # These are recorded after the original test, not used as a prefilter.
                    row["gcd_q_r"] = gcd(q, r)
                    row["q_half_power"] = list(power((2, 1), D//2, q))
                    row["r_half_power"] = list(power((2, 1), D//2, r))
                    row["article_period_conditions"] = (
                        row["gcd_q_r"] == 1 and row["q_half_power"] == [q-1, 0]
                        and row["r_half_power"] == [r-1, 0])
                    hits.append(row)
                    found.write(json.dumps(row)+"\n")
                    found.flush()
                    print(json.dumps({"counterexample": {key: row[key] for key in
                        ("a", "c", "p", "D", "k", "N", "S0", "S1", "route")}}), flush=True)
                candidates.write(json.dumps(row)+"\n")
            per_a.append({"a": a, "counts": dict(counts-before)})
    summary = {
        "date": "2026-12-03", "construction": "n=3; q=D-1; r=aD+1; aD-a+1=cp^3; k=cD/8",
        "requested_bounds": {"a_max": a_max, "c_max": c_max, "D_max": D_max},
        "effective_a_max": effective_a_max, "effective_D_max": effective_D_max,
        "derived_p_max": p_max, "prime_count_in_derived_range": len(primes),
        "effective_c_values": [c for c in range(1, c_max+1, 2) if c % 3 and c*c < effective_a_max],
        "structural_conditions": "6|a; D=8 mod 24; c positive odd; p prime >=5; p does not divide D; 3 does not divide k; 8k<p^3",
        "cofactor_primality_prefilter": False, "local_period_prefilter": False,
        "non_coprime_factors_kept": True, "counts": dict(counts),
        "timings": {**dict(timings), "scan_including_classification_and_IO_seconds": perf_counter()-started},
        "seed": seed, "random_trials_limit": 6,
        "tuple_order": "a ascending, p ascending", "candidate_tuple_sha256": digest.hexdigest(),
        "counterexamples": len(hits), "smallest_p": min((row["p"] for row in hits), default=None),
        "smallest_N": min((row["N"] for row in hits), default=None),
        "anomalies": counts["direct_certificate_conflicts"]+counts["unexpected_hybrid_outputs"],
        "runtime": {"python": sys.version, "platform": platform.platform()},
    }
    (output / "scan_summary.json").write_text(json.dumps(summary, indent=2), encoding="utf-8")
    (output / "per_a.json").write_text(json.dumps(per_a, indent=2), encoding="utf-8")
    print(json.dumps(summary, indent=2), flush=True)
    if summary["anomalies"]:
        raise RuntimeError("Recorded a conflict or nonconclusive classification; inspect saved candidates")
    return summary


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--a-max", type=int, default=1000)
    parser.add_argument("--c-max", type=int, default=100)
    parser.add_argument("--D-max", type=int, default=10**17)
    parser.add_argument("--seed", type=int, default=20261203)
    parser.add_argument("--output", default="runs/main")
    args = parser.parse_args()
    run(args.a_max, args.c_max, args.D_max, args.seed, args.output)
