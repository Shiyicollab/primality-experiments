"""Read-only exact checks of the four published construction counterexamples."""
import json
from pathlib import Path

from article_algorithms import hybrid_test, original_terms, power
from prime_certificates import verify_prime
from verify import matrix_trace


def main():
    directory = Path(__file__).resolve().parent / 'results'
    rows = json.loads((directory / 'verified_counterexamples.json').read_text())
    nodes = json.loads((directory / 'prime_certificates.json').read_text())
    assert len(rows) == 4
    for row in rows:
        a, c, p, D, k, N = (row[key] for key in ('a', 'c', 'p', 'D', 'k', 'N'))
        assert 0 < a <= 1000 and 0 < c <= 100 and 0 < D <= 10**17
        assert a % 6 == 0 and D % 24 == 8 and c % 2 == 1 and D % p
        assert a*D-a+1 == c*p**3 and 8*k == c*D and k % 3 and 8*k < p**3
        assert 1 < row['q'] == D-1 and 1 < row['r'] == a*D+1
        assert N == row['q']*row['r'] == 8*k*p**3-1
        assert original_terms(k, p, 3) == (N, [0, 0])
        assert matrix_trace((N+1)//4, N) == matrix_trace((N+1)//(4*p), N) == 0
        for key in ('p', 'q', 'r'):
            assert verify_prime(row[key], nodes)
        for key in ('q', 'r'):
            assert power((2, 1), D//2, row[key]) == (row[key]-1, 0)
        assert hybrid_test(N, p, seed=20261203, trials=6) == row['hybrid']
        assert row['hybrid']['status'] == 'COMPOSITE'
    print(json.dumps({'status': 'PASS', 'counterexamples_checked': len(rows),
                      'coverage': 'four stored counterexamples; no full-box rerun'}))


if __name__ == '__main__':
    main()
