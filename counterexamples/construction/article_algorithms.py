"""Exact arithmetic for the supplied article, Algorithms 1-2 and (5.3)-(5.4).

Python 3.10+, standard library only. The input p is assumed already certified prime.
The identities in printed equation (5.5) are transposed. This implementation uses
P_(L/(4p))(x) = 2*z0 and P_(L/4)(x) = 2*v0, as required by Theorem 7.
"""

from math import gcd, isqrt
import random


def primes_up_to(limit):
    flags = bytearray(b"\x01") * (limit + 1)
    flags[:2] = b"\x00\x00"
    for p in range(2, isqrt(limit) + 1):
        if flags[p]:
            flags[p*p:limit+1:p] = b"\x00" * ((limit-p*p)//p + 1)
    return [p for p in range(2, limit + 1) if flags[p]]


def multiply(left, right, modulus):
    a, b = left
    c, d = right
    ac, bd = a*c, b*d
    return ((ac + 3*bd) % modulus,
            ((a+b)*(c+d) - ac - bd) % modulus)


def power(base, exponent, modulus):
    result = (1, 0)
    base = (base[0] % modulus, base[1] % modulus)
    while exponent:
        if exponent & 1:
            result = multiply(result, base, modulus)
        a, b = base
        base = ((a*a + 3*b*b) % modulus, (2*a*b) % modulus)
        exponent >>= 1
    return result


def dickson(index, x, modulus):
    """P_index(x), using P_(2j), P_(2j+1), P_(2j+2) doubling identities."""
    a, b = 2 % modulus, x % modulus
    x %= modulus
    for bit in bin(index)[2:]:
        middle = (a*b - x) % modulus
        if bit == "0":
            a, b = (a*a - 2) % modulus, middle
        else:
            a, b = middle, (b*b - 2) % modulus
    return a


def original_terms(k, p, n=3):
    modulus = 8*k*p**n - 1
    terms = [dickson(2*k*p*p, 4, modulus)]
    for _ in range(n-2):
        terms.append(dickson(p, terms[-1], modulus))
    return modulus, terms


def parameters(modulus, p):
    if modulus <= 1 or p <= 2 or p == 3:
        raise ValueError("Algorithm 2 requires N > 1 and an odd prime p != 3")
    total = modulus + 1
    cofactor = total
    s = n = 0
    while cofactor % 2 == 0:
        s += 1
        cofactor //= 2
    while cofactor % p == 0:
        n += 1
        cofactor //= p
    known = (1 << s) * p**n
    bound = 6*known - (1 if known % 3 == 1 else 5)
    if s < 2 or n < 1 or total % 3 == 0 or cofactor >= bound:
        raise ValueError("Input does not satisfy (3.1)-(3.2)")
    return total, s, n, known, cofactor


def verify_certificate(modulus, p, x, y):
    total = modulus + 1
    norm = (x*x - 3*y*y) % modulus
    if norm != 4 % modulus:
        return {"accepted": False, "norm": norm}
    inverse_two = (modulus + 1)//2
    w = (x*inverse_two % modulus, y*inverse_two % modulus)
    z = power(w, total//(4*p), modulus)
    v = power(z, p, modulus)
    return {"accepted": v[0] == 0 and z[0] != 0,
            "norm": norm, "previous_trace": 2*z[0] % modulus,
            "terminal_trace": 2*v[0] % modulus}


def deterministic_test(modulus, p):
    """Literal lexicographic search order of Algorithm 2, including (-H,-H).

    COMPOSITE_ERH denotes the article's last return (line 30), whose justification
    uses ERH. Other outputs have unconditional witnesses under the article's
    theorems. A FAILED_VERIFY output records the full construction for replay.
    """
    total, s, n, known, cofactor = parameters(modulus, p)
    if modulus % 3 == 0:
        return {"status": "COMPOSITE", "reason": "FACTOR", "factor": 3,
                "pairs": 0, "line": 3}
    bits = (modulus-1).bit_length()  # ceil(log2(N)), computed without floats
    height = 20*bits + 50
    exponent = (modulus*modulus-1)//p
    if s == 2:
        delta = pow(3, (modulus-3)//4, modulus)
        if (3*delta*delta + 1) % modulus:
            return {"status": "COMPOSITE", "reason": "SCALAR_CHECK",
                    "delta": delta, "pairs": 0, "line": 6}
        alpha = (0, delta)
    else:
        alpha = (2, 1)
    g_two = power(alpha, p**n*cofactor, modulus)
    pairs = 0
    for a in range(-height, height+1):
        for b in range(-height, height+1):
            pairs += 1
            norm = (a*a - 3*b*b) % modulus
            common = gcd(norm, modulus)
            if 1 < common < modulus:
                return {"status": "COMPOSITE", "reason": "FACTOR",
                        "factor": common, "a": a, "b": b, "pairs": pairs,
                        "line": 15}
            if common != 1:
                continue
            xi_power = power((a, b), exponent, modulus)
            if xi_power == (1, 0):
                continue
            inverse_norm = pow(norm, -1, modulus)
            v = ((a*a + 3*b*b)*inverse_norm % modulus,
                 2*a*b*inverse_norm % modulus)
            g_p = power(v, (1 << s)*cofactor, modulus)
            w = multiply(g_two, g_p, modulus)
            x, y = 2*w[0] % modulus, 2*w[1] % modulus
            verified = verify_certificate(modulus, p, x, y)
            return {"status": "PRIME" if verified["accepted"] else "COMPOSITE",
                    "reason": "CERTIFICATE" if verified["accepted"] else "FAILED_VERIFY",
                    "line": 23 if verified["accepted"] else 25,
                    "pairs": pairs, "a": a, "b": b, "H": height,
                    "x": x, "y": y, "xi_power": list(xi_power),
                    "verification": verified}
    return {"status": "COMPOSITE_ERH", "reason": "EXHAUSTED",
            "pairs": pairs, "line": 30, "H": height}


def randomized_trial(modulus, p, generator):
    """One literal trial of Algorithm 1 in the supplied article."""
    a = generator.randrange(modulus)
    b = generator.randrange(modulus)
    while a == 0 and b == 0:
        a, b = generator.randrange(modulus), generator.randrange(modulus)
    norm = (a*a - 3*b*b) % modulus
    common = gcd(norm, modulus)
    details = {"a": a, "b": b}
    if 1 < common < modulus:
        return {**details, "status": "COMPOSITE", "reason": "FACTOR",
                "factor": common, "line": 4}
    if common == modulus:
        return {**details, "status": "COMPOSITE", "reason": "NONZERO_NORM_ZERO",
                "line": 7}
    inverse_norm = pow(norm, -1, modulus)
    w = ((a*a+3*b*b)*inverse_norm % modulus, 2*a*b*inverse_norm % modulus)
    z = power(w, (modulus+1)//(4*p), modulus)
    g_z = gcd(z[0], modulus)
    details["previous_trace"] = 2*z[0] % modulus
    if 1 < g_z < modulus:
        return {**details, "status": "COMPOSITE", "reason": "FACTOR",
                "factor": g_z, "line": 13}
    if g_z == modulus:
        return {**details, "status": "INCONCLUSIVE", "line": 16}
    v = power(z, p, modulus)
    details["terminal_trace"] = 2*v[0] % modulus
    if v[0] == 0:
        return {**details, "status": "PRIME", "reason": "CERTIFICATE", "line": 21,
                "x": 2*w[0] % modulus, "y": 2*w[1] % modulus}
    g_v = gcd(v[0], modulus)
    if 1 < g_v < modulus:
        return {**details, "status": "COMPOSITE", "reason": "FACTOR",
                "factor": g_v, "line": 25}
    return {**details, "status": "INCONCLUSIVE", "line": 27}


def hybrid_test(modulus, p, seed=20261130, trials=6):
    """Up to six Algorithm 1 trials, then Algorithm 2 only if all inconclusive.

    A per-input seed makes results independent of traversal order. Randomness is
    used to find a witness, never to assert probable primality without a proof.
    """
    parameters(modulus, p)
    if modulus % 3 == 0:
        return {"status": "COMPOSITE", "method": "factor_3", "factor": 3}
    effective_seed = seed ^ modulus ^ (p << 16)
    generator = random.Random(effective_seed)
    history = []
    for _ in range(trials):
        result = randomized_trial(modulus, p, generator)
        history.append(result)
        if result["status"] != "INCONCLUSIVE":
            return {"status": result["status"], "method": "algorithm1",
                    "seed": seed, "effective_seed": effective_seed,
                    "random_trials": history}
    result = deterministic_test(modulus, p)
    return {"status": result["status"], "method": "algorithm2_fallback",
            "seed": seed, "effective_seed": effective_seed,
            "random_trials": history, "algorithm2": result}


def trial_prime(value):
    return value >= 2 and all(value % d for d in range(2, isqrt(value)+1))


def self_check():
    # Independent linear recurrence, and independent quadratic-ring computation.
    for modulus in range(3, 140, 2):
        for x in (0, 1, 4, 7):
            a, b = 2 % modulus, x % modulus
            for index in range(50):
                assert dickson(index, x, modulus) == a
                a, b = b, (x*b-a) % modulus
        for index in range(30):
            assert dickson(index, 4, modulus) == 2*power((2, 1), index, modulus)[0] % modulus
    checks = 0
    for modulus in range(3, 3000, 4):
        for p in primes_up_to(min(modulus+1, 200)):
            if p in (2, 3):
                continue
            try:
                parameters(modulus, p)
            except ValueError:
                continue
            result = deterministic_test(modulus, p)
            assert result["status"] != "COMPOSITE_ERH"
            assert (result["status"] == "PRIME") == trial_prime(modulus), (modulus, p, result)
            if result["status"] == "PRIME":
                x = result["x"]
                assert dickson((modulus+1)//4, x, modulus) == 0
                assert dickson((modulus+1)//(4*p), x, modulus) != 0
            checks += 1
            hybrid = hybrid_test(modulus, p)
            assert hybrid["status"] != "COMPOSITE_ERH"
            assert (hybrid["status"] == "PRIME") == trial_prime(modulus), (modulus, p, hybrid)
            if hybrid["method"] == "algorithm1":
                final = hybrid["random_trials"][-1]
                if final["status"] == "PRIME":
                    assert verify_certificate(modulus, p, final["x"], final["y"])["accepted"]
                elif final["reason"] == "FACTOR":
                    assert 1 < final["factor"] < modulus and modulus % final["factor"] == 0
    return {"small_admissible_inputs": checks, "status": "PASS"}


if __name__ == "__main__":
    import json
    print(json.dumps(self_check()))
