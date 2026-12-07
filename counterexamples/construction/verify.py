"""Independently enumerate every (a,c,p), verify every trace, and certify factors."""

import argparse
from collections import Counter
import hashlib
import json
from math import gcd
from pathlib import Path
from time import perf_counter

from article_algorithms import hybrid_test, original_terms, power, self_check
from prime_certificates import certify_or_factor, verify_prime


def independent_primes(limit):
    # Incremental trial division, independent of search.py's Eratosthenes sieve.
    found = [2] if limit >= 2 else []
    for n in range(3, limit+1, 2):
        prime = True
        for p in found:
            if p*p > n:
                break
            if n % p == 0:
                prime = False
                break
        if prime:
            found.append(n)
    return found


def matrix_product(A, B, N):
    a, b, c, d = A
    e, f, g, h = B
    return ((a*e+b*g) % N, (a*f+b*h) % N,
            (c*e+d*g) % N, (c*f+d*h) % N)


def matrix_trace(index, N):
    result, base = (1, 0, 0, 1), (4, N-1, 1, 0)
    while index:
        if index & 1:
            result = matrix_product(result, base, N)
        base = matrix_product(base, base, N)
        index >>= 1
    return (result[0]+result[3]) % N


def run(directory="results"):
    directory = Path(directory)
    started = perf_counter()
    summary = json.loads((directory / "scan_summary.json").read_text())
    limits = summary["requested_bounds"]
    assert summary["anomalies"] == 0
    p_max = summary["derived_p_max"]
    D_eff = limits["D_max"]-(limits["D_max"]-8) % 24
    a_eff = limits["a_max"]-limits["a_max"] % 6
    upper = a_eff*(D_eff-1)+1
    assert p_max**3 <= upper < (p_max+1)**3
    primes = [p for p in independent_primes(p_max) if p >= 5]
    assert len(primes) == summary["prime_count_in_derived_range"]
    cubes = [(p, p**3) for p in primes]
    expected = set()
    trial_count = 0
    tick = perf_counter()
    # Deliberately do NOT impose c^2<a or compute c by modular inversion here.
    # All odd c<=the requested c_max are enumerated; exact inequalities decide.
    for a in range(6, limits["a_max"]+1, 6):
        for c in range(1, limits["c_max"]+1, 2):
            max_cube = (a*(D_eff-1)+1)//c
            for p, p3 in cubes:
                if p3 > max_cube:
                    break
                trial_count += 1
                numerator = c*p3+a-1
                if numerator % a:
                    continue
                D = numerator//a
                if not (0 < D <= limits["D_max"] and D % 24 == 8 and D % p):
                    continue
                if (c*D) % 8:
                    continue
                k = c*D//8
                if k <= 0 or k % 3 == 0 or 8*k >= p3:
                    continue
                expected.add((a, c, p, D))
    enumeration_seconds = perf_counter()-tick
    recorded = set()
    counts = Counter()
    rows = []
    tick = perf_counter()
    for line in (directory / "candidates.jsonl").open(encoding="utf-8"):
        row = json.loads(line)
        a, c, p, D = (row[key] for key in ("a", "c", "p", "D"))
        item = (a, c, p, D)
        assert item not in recorded
        recorded.add(item)
        k, N = row["k"], row["N"]
        assert row["q"] == D-1 and row["r"] == a*D+1
        assert row["q"]*row["r"] == N == 8*k*p**3-1
        assert matrix_trace((N+1)//4, N) == row["S1"]
        counts["verified_terminal_traces"] += 1
        if row["S1"] == 0:
            counts["terminal_zero"] += 1
            assert row["S0"] == matrix_trace((N+1)//(4*p), N)
            original_N, original = original_terms(k, p, 3)
            assert original_N == N and original == [0, 0]
            assert power((2, 1), (N+1)//2, N) == (N-1, 0)
            assert row["hybrid"] == hybrid_test(N, p, seed=summary["seed"], trials=6)
            decision = row["hybrid"]
            if decision["method"] == "algorithm1":
                history = decision["random_trials"]
                assert 1 <= len(history) <= 6
                assert all(x["status"] == "INCONCLUSIVE" for x in history[:-1])
                last = history[-1]
                assert last["status"] == "COMPOSITE"
                if last["reason"] == "FACTOR":
                    f = last["factor"]
                    assert 1 < f < N and N % f == 0
            else:
                assert decision["method"] == "algorithm2_fallback"
                assert len(decision["random_trials"]) == 6
                assert all(x["status"] == "INCONCLUSIVE" for x in decision["random_trials"])
                assert decision["algorithm2"]["status"] == "COMPOSITE"
            rows.append(row)
    trace_seconds = perf_counter()-tick
    assert recorded == expected, (len(recorded-expected), len(expected-recorded))
    assert len(recorded) == summary["counts"]["admissible_candidates"]
    digest = hashlib.sha256()
    for a, c, p, D in sorted(expected, key=lambda item: (item[0], item[2])):
        digest.update(f"{a},{c},{p},{D}\n".encode("ascii"))
    assert digest.hexdigest() == summary["candidate_tuple_sha256"]
    recorded_hits = [json.loads(line) for line in (directory / "counterexamples.jsonl").read_text().splitlines()]
    assert recorded_hits == rows and len(rows) == summary["counterexamples"]
    tick = perf_counter()
    nodes = {}
    strict_count = 0
    for row in rows:
        factor_checks = {key: certify_or_factor(row[key], nodes) for key in ("p", "q", "r")}
        row["factor_checks"] = factor_checks
        for key in ("p", "q", "r"):
            if factor_checks[key]["status"] == "PRIME":
                assert verify_prime(row[key], nodes)
        row["strict_article_construction"] = (row["article_period_conditions"]
            and all(result["status"] == "PRIME" for result in factor_checks.values()))
        strict_count += row["strict_article_construction"]
    prime_certificate_seconds = perf_counter()-tick
    checks = self_check()
    result = {"status": "PASS", "independent_enumeration": {
        "method": "all (a,c,p), direct divisibility; no modular-inverse c and no c^2<a shortcut",
        "parameter_trials": trial_count, "candidate_count": len(expected),
        "candidate_tuple_sha256": digest.hexdigest(), "seconds": enumeration_seconds},
        "all_traces_verified": dict(counts), "trace_method": "trace of [[4,-1],[1,0]] raised to the index",
        "trace_and_hybrid_replay_seconds": trace_seconds,
        "prime_certificate_seconds": prime_certificate_seconds,
        "prime_certificate_nodes": len(nodes), "strict_article_counterexamples": strict_count,
        "small_input_checks": checks, "total_verification_seconds": perf_counter()-started}
    (directory / "verification.json").write_text(json.dumps(result, indent=2), encoding="utf-8")
    (directory / "prime_certificates.json").write_text(json.dumps(nodes, indent=2), encoding="utf-8")
    (directory / "verified_counterexamples.json").write_text(json.dumps(rows, indent=2), encoding="utf-8")
    print(json.dumps(result, indent=2))
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--directory", default="results")
    run(parser.parse_args().directory)
