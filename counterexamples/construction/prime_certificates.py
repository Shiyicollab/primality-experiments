"""Construct and verify elementary full-(n-1)-factorization prime certificates.

Probable-prime screening is used ONLY to help factor integers while constructing
certificates. Every final primality statement is checked recursively using exact
modular equalities and gcds; it does not depend on the screening being conclusive.
"""

from collections import Counter
from math import gcd, prod


def probable_prime(n):
    if n < 2:
        return False
    bases = (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37)
    for p in bases:
        if n % p == 0:
            return n == p
    d, s = n-1, 0
    while d % 2 == 0:
        d //= 2
        s += 1
    for a in bases:
        x = pow(a, d, n)
        if x in (1, n-1):
            continue
        for _ in range(s-1):
            x = x*x % n
            if x == n-1:
                break
        else:
            return False
    return True


def find_factor(n):
    for p in (2, 3, 5, 7, 11, 13):
        if n % p == 0:
            return p
    for constant in range(1, 101):
        x = y = 2
        for _ in range(200000):
            x = (x*x+constant) % n
            y = (y*y+constant) % n
            y = (y*y+constant) % n
            d = gcd(abs(x-y), n)
            if 1 < d < n:
                return d
            if d == n:
                break
    raise RuntimeError(f"factor construction did not finish for {n}")


def factor_for_certificate(n):
    if n == 1:
        return Counter()
    if probable_prime(n):
        return Counter({n: 1})
    d = find_factor(n)
    return factor_for_certificate(d)+factor_for_certificate(n//d)


def make_certificate(n, nodes):
    if str(n) in nodes:
        return
    if n == 2:
        nodes["2"] = {"prime": 2, "base_case": True}
        return
    factors = factor_for_certificate(n-1)
    assert prod(q**e for q, e in factors.items()) == n-1
    for q in factors:
        make_certificate(q, nodes)
    for base in range(2, min(n, 10000)):
        if pow(base, n-1, n) != 1:
            continue
        checks = {str(q): gcd(pow(base, (n-1)//q, n)-1, n) for q in factors}
        if all(value == 1 for value in checks.values()):
            nodes[str(n)] = {"prime": n, "base": base,
                "n_minus_one_factors": {str(q): e for q, e in sorted(factors.items())},
                "gcd_checks": checks}
            return
    raise RuntimeError(f"No exact prime certificate found for {n}; no primality claim is made")


def verify_prime(n, nodes, proved=None):
    if proved is None:
        proved = set()
    if n in proved:
        return True
    node = nodes[str(n)]
    assert node["prime"] == n
    if n == 2:
        assert node.get("base_case") is True
    else:
        assert n > 2
        factors = {int(q): int(e) for q, e in node["n_minus_one_factors"].items()}
        assert factors and all(2 <= q < n and e > 0 for q, e in factors.items())
        assert prod(q**e for q, e in factors.items()) == n-1
        for q in factors:
            verify_prime(q, nodes, proved)
        base = node["base"]
        assert 1 < base < n and pow(base, n-1, n) == 1
        for q in factors:
            assert gcd(pow(base, (n-1)//q, n)-1, n) == 1
    proved.add(n)
    return True


def certify_or_factor(n, nodes):
    factors = factor_for_certificate(n)
    assert prod(q**e for q, e in factors.items()) == n
    if factors != Counter({n: 1}):
        d = min(factors)
        assert 1 < d < n and n % d == 0
        return {"status": "COMPOSITE", "factor": d, "cofactor": n//d}
    make_certificate(n, nodes)
    verify_prime(n, nodes)
    return {"status": "PRIME", "certificate_node": str(n)}
